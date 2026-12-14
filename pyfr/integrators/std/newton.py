"""Steady compressible Navier–Stokes via matrix-free Newton–GMRES."""

import math
from pathlib import Path
import re

import numpy as np

from pyfr.integrators.std._newton import NewtonSolver, NewtonStep
from pyfr.integrators.std.base import BaseStdIntegrator
from pyfr.mpiutil import get_comm_rank_root, mpi, scal_coll
from pyfr.plugins.base import init_csv
from pyfr.plugins.writer import WriterPlugin


class NewtonKrylovIntegrator(BaseStdIntegrator):
    controller_has_variable_dt = False
    controller_needs_errest = False
    stepper_nregs = 2
    section = 'solver-newton-krylov'

    def __init__(self, backend, systemcls, mesh, initsoln, cfg):
        if systemcls.name != 'navier-stokes' or backend.fpdtype != np.float64:
            raise ValueError('Newton–Krylov needs double precision navier-stokes')
        if (cfg.get('solver', 'shock-capturing', 'none') != 'none' or
                cfg.getint('soln-filter', 'nsteps', 0)):
            raise ValueError('Disable shock capturing and filtering for Newton')

        # The spatial operator must be autonomous. Avoid running time-based
        # plugins or modifying a trial state behind the nonlinear solver.
        for s in cfg.sections():
            if s.startswith(('solver-plugin-', 'soln-plugin-')):
                if s not in {'solver-plugin-source', 'soln-plugin-writer'}:
                    raise ValueError(f'Newton–Krylov does not support [{s}]')
            if s.startswith('soln-bcs-') or s == 'solver-plugin-source':
                if any(re.search(r'\bt\b', v) for v in cfg.items(s).values()):
                    raise ValueError(f'Time-dependent data in [{s}]')

        self.comm, self.rank, self.root = get_comm_rank_root()
        self.engine = NewtonSolver(cfg, self._sum, self._max)
        self.pc = cfg.get(self.section, 'preconditioner', 'element')
        self.every = cfg.getint(self.section, 'write-every', 0)
        if self.pc not in {'element', 'none'} or self.every < 0:
            raise ValueError('Invalid Newton preconditioner or output interval')
        cfg.get(self.section, 'file', 'newton.csv')
        paths = [Path(cfg.get(self.section, 'file')).parent]
        writer = 'soln-plugin-writer'
        if writer in cfg.sections():
            if (cfg.get(writer, 'region', '*') != '*' or
                    cfg.getbool(writer, 'write-gradients', False)):
                raise ValueError('Newton checkpoints require full solution fields')
            if self.every and not re.search(r'{n[:}]', cfg.get(writer, 'basename')):
                raise ValueError('Use {n} in the Newton checkpoint basename')
            cfg.getfloat(writer, 'dt-out', 1.)
            paths.append(Path(cfg.getpath(writer, 'basedir', '.')))

        # NativeWriter determines the filesystem and scans for existing
        # numbered checkpoints during construction on every rank.
        error = None
        if self.rank == self.root:
            try:
                for path in paths:
                    path.mkdir(parents=True, exist_ok=True)
            except OSError as exc:
                error = str(exc)
        if error := self.comm.bcast(error, root=self.root):
            raise OSError(error)

        # BaseIntegrator stores compatibility metadata for the native writer.
        # Neither the time step nor tend controls the steady iterations.
        cfg.getfloat('solver-time-integrator', 'dt', 1.)
        cfg.getfloat('solver-time-integrator', 'tend', 1.)
        self.nfevals = 0
        self.last = None
        super().__init__(backend, systemcls, mesh, initsoln, cfg)
        self.system.elementscls.validate_formulation(self)
        self.parts = []
        start = 0
        for etype, banks in zip(self.system.ele_types, self.system.ele_banks):
            shape = banks[0].ioshape
            end = start + math.prod(shape)
            self.parts.append((etype, slice(start, end), shape))
            start = end
        self.nlocal = start

    def _get_plugins(self, initsoln):
        # Geometry is available here, before system.commit releases ele_map.
        # Keep one inverse length per element, not all metric arrays.
        self.kappa = {}
        if self.pc == 'element':
            bad = False
            for name, ele in self.system.ele_map.items():
                smat = ele.smat_at_np('upts')
                invdet = ele.rcpdjac_at_np('upts')
                metric = np.sqrt(np.einsum('ipje,ipje->pe', smat, smat))
                k = 0.5*(ele.basis.order + 1)**2*(metric*invdet).max(axis=0)
                bad |= not (np.isfinite(k) & (k > 0)).all()
                self.kappa[name] = k
            if self._max(int(bad)):
                raise ValueError('Invalid Newton preconditioner geometry')
        return super()._get_plugins(initsoln)

    def _sum(self, a):
        self.comm.Allreduce(mpi.IN_PLACE, a, op=mpi.SUM)
        return a

    def call_plugin_dt(self, tstart, dt):
        # Writer output is scheduled by iteration instead of physical time.
        pass

    def _max(self, a):
        return scal_coll(self.comm.Allreduce, a, op=mpi.MAX)

    def _read(self, index):
        # In particular, OpenMP bank.get() may return a view. Always detach
        # the accepted iterate and the cached base residual from both banks.
        field = np.empty(self.nlocal)
        for (_, ix, shape), banks in zip(self.parts, self.system.ele_banks):
            field[ix].reshape(shape)[:] = banks[index].get()
        return field

    def _install(self, q):
        for (_, ix, shape), banks in zip(self.parts, self.system.ele_banks):
            banks[0].set(q[ix].reshape(shape))
        self._invalidate_caches()

    def _rhs(self, q):
        bad = not np.isfinite(q).all()
        if not bad:
            for _, ix, shape in self.parts:
                u = q[ix].reshape(shape)
                rho, mom = u[:, 0], u[:, 1:-1]
                mom2 = np.einsum('pve,pve->pe', mom, mom)
                if (rho <= 0).any() or not (2*rho*u[:, -1] > mom2).all():
                    bad = True
                    break
        if self._max(int(bad)):
            return None

        self._install(q)
        self.system.rhs(self.tcurr, 0, 1)
        self.backend.wait()
        self.nfevals += 1
        return self._read(1)

    def _precon(self, q, shift):
        if self.pc == 'none':
            return lambda v: v

        # Right scaling by a local acoustic + viscous stiffness estimate.
        # Freeze the scales across the entire GMRES solve. This changes
        # conditioning, never the discretization or the steady residual.
        c = self.cfg.items_as('constants', float)
        gamma = c['gamma']
        visc = self.cfg.get('solver', 'viscosity-correction', 'none')
        scales = []
        for name, ix, shape in self.parts:
            u = q[ix].reshape(shape)
            rho, mom = u[:, 0], u[:, 1:-1]
            vel2 = np.einsum('pve,pve->pe', mom, mom)/rho**2
            cpt = gamma*(u[:, -1]/rho - 0.5*vel2)
            speed = np.sqrt(vel2) + np.sqrt((gamma - 1)*cpt)
            nu = c['mu']/rho
            if visc == 'sutherland':
                nu *= ((cpt/c['cpTref'])**1.5 *
                       (c['cpTref'] + c['cpTs'])/(cpt + c['cpTs']))
            nu *= max(4/3, gamma/c['Pr'])
            k = self.kappa[name]
            scales.append(1/(shift + k*speed.max(0) + k**2*nu.max(0)))

        def apply(v):
            out = np.empty_like(v)
            for (_, ix, shape), scale in zip(self.parts, scales):
                np.multiply(v[ix].reshape(shape), scale,
                            out=out[ix].reshape(shape))
            return out
        return apply

    def _peak(self, r):
        # Locate a global infinity norm even with mixed-type partitions.
        best = (-1.,)
        fields = self.system.elementscls.convars(self.system.ndims, self.cfg)
        for i, (name, ix, shape) in enumerate(self.parts):
            if ix.start == ix.stop:
                continue
            a = r[ix]
            j = max((a.argmin(), a.argmax()), key=lambda i: abs(a[i]))
            if abs(a[j]) > best[0]:
                p, v, e = np.unravel_index(j, shape)
                eid = self.system.mesh.eidxs[name][e]
                xyz = self.system.ele_ploc_upts[i][p, :, e]
                best = (abs(a[j]), name, eid, p, fields[v], *xyz)
        peaks = self.comm.gather(best, root=self.root)
        if self.rank == self.root:
            return max(peaks, key=lambda x: x[0])[1:]

    def _report(self, step, q, r):
        self.last = step
        peak = self._peak(r)
        if self.rank == self.root:
            self.csv(*step, self.nfevals, *peak)
            print(f'Newton {step.iteration} {step.status} '
                  f'rhs_inf={step.rhs_inf:.6e} rms={step.rhs_rms:.6e} '
                  f'alpha={step.alpha:.3g} gmres={step.gmres_iters} '
                  f'peak={peak[0]}[{peak[1]}] {peak[3]}', flush=True)

        final = step.status in {'converged', 'stalled', 'maxiter'}
        if final or (step.alpha and self.every and not step.iteration % self.every):
            # Trial evaluations overwrite bank 0, including on rejected steps.
            self._install(q)
            for plugin in self.plugins:
                if isinstance(plugin, WriterPlugin):
                    plugin.write_now(self, force=True)

    def collect_stats(self, stats):
        super().collect_stats(stats)
        stats.set('solver-time-integrator', 'nfevals', self.nfevals)
        if self.last:
            for key, value in self.last._asdict().items():
                stats.set(self.section, key, value)

    def run(self):
        error = None
        if self.rank == self.root:
            xyz = list('xyz'[:self.system.ndims])
            header = ','.join([*NewtonStep._fields, 'nfevals', 'element_type',
                               'element_id', 'point', 'component', *xyz])
            try:
                self.csv = init_csv(self.cfg, self.section, header, nflush=1)
            except OSError as exc:
                error = str(exc)
        if error := self.comm.bcast(error, root=self.root):
            raise OSError(error)

        try:
            self.backend.wait()
            last = self.engine.solve(self._read(0), self._rhs,
                                     self._precon, self._report)
        finally:
            self._finalise_plugins()
            if self.rank == self.root:
                self.csv.outf.close()

        if last.status != 'converged':
            raise RuntimeError(f'Newton–Krylov {last.status} after '
                               f'{last.iteration} attempts, '
                               f'rhs_inf={last.rhs_inf:.6e}')
