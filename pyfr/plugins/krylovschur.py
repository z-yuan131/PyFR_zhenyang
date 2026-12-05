"""Distributed real Krylov--Schur with a reverse-communication operator.

Only the small projected eigensystem is complex.  The factorization is
A V_m = V_m H_m + v_{m+1} b^T.  After a Schur restart b is dense;
it must not be replaced by the last Hessenberg entry.
"""

import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np

from pyfr.inifile import Inifile
from pyfr.mpiutil import get_comm_rank_root, mpi
from pyfr.plugins.base import BaseSolverPlugin
from pyfr.util import first
from pyfr.writers.native import NativeWriter


class KrylovSchurRCISession:
    def __init__(self, nloc, nglob, *, k=6, which='LM', ncv=None,
                 tol=1e-6, maxiter=None, v0=None, comm=None):
        from scipy import linalg

        self._la = linalg
        self.comm = comm
        self.nloc, self.nglob, self.k = int(nloc), int(nglob), int(k)
        self.which = which
        self.ncv = int(ncv if ncv is not None else
                       min(self.nglob, max(2*k + 10, 20)))
        self.maxiter = int(maxiter if maxiter is not None else 300)
        self._tol = float(tol)
        if not 1 <= self.k < self.nglob or self.nloc < 0:
            raise ValueError('Require 1 <= k < nglob and nloc >= 0')
        if not self.k + 2 <= self.ncv <= self.nglob:
            raise ValueError('Require k + 2 <= ncv <= nglob')
        if which not in {'LM', 'LR', 'LI'}:
            raise ValueError('Krylov-Schur supports LM, LR, and LI')
        if not np.isfinite(tol) or tol <= 0 or self.maxiter < 1:
            raise ValueError('tol and maxiter must be positive')
        if self._sum(self.nloc) != self.nglob:
            raise ValueError('Local row counts do not sum to nglob')

        self._v = np.zeros((self.nloc, self.ncv + 1))
        self._h = np.zeros((self.ncv + 1, self.ncv))
        self._m = self.nops = self.nrestarts = self.ncycles = 0
        self._pending = self._finished = False
        self.reason = ''
        self._vals = np.empty(0, complex)
        self._coeff = np.empty((0, 0), complex)
        self.residuals = np.empty(0)
        self._selected = np.empty(0, dtype=int)
        rank = comm.rank if comm is not None else 0
        rng = np.random.default_rng(1234 + rank)
        x = rng.standard_normal(self.nloc) if v0 is None else np.asarray(v0)
        if x.shape != (self.nloc,) or np.iscomplexobj(x):
            raise ValueError('v0 must be a real local vector of length nloc')
        x = np.asarray(x, dtype=float)
        if self._sum(int(not np.isfinite(x).all())):
            raise ValueError('Initial vector must be finite')
        norm = self._norm(x)
        if norm == 0:
            raise ValueError('Initial vector must be nonzero')
        self._v[:, 0] = x/norm

    def _sum(self, x):
        if self.comm is None:
            return x
        if isinstance(x, np.ndarray):
            result = np.empty_like(x)
            self.comm.Allreduce(x, result)
            return result
        return self.comm.allreduce(x)

    def _norm(self, x):
        return np.sqrt(self._sum(float(np.vdot(x, x).real)))

    def _root_call(self, fn):
        # All ranks use identical Schur transformations and control decisions.
        result = None
        if self.comm is None or self.comm.rank == 0:
            try:
                result = (None, fn())
            except Exception as exc:
                result = (str(exc), None)
        if self.comm is not None:
            result = self.comm.bcast(result, root=0)
        if result[0] is not None:
            raise RuntimeError(f'Projected eigensolve failed: {result[0]}')
        return result[1]

    @property
    def done(self):
        return self._finished

    @property
    def needs_operator(self):
        return self._pending and not self.done

    @property
    def nconv(self):
        return len(self._selected)

    def _get_requested_x(self):
        if not self.needs_operator:
            raise RuntimeError('No pending operator request')
        return self._v[:, self._m].copy()

    @property
    def converged_residuals(self):
        return self.residuals[self._selected].copy()

    def _key(self, z):
        return {'LM': abs(z), 'LR': z.real, 'LI': abs(z.imag)}[self.which]

    def _groups(self, vals):
        # scipy.linalg.eig of a real matrix returns conjugate pairs adjacent.
        groups, i = [], 0
        while i < len(vals):
            width = 2 if vals[i].imag != 0 else 1
            groups.append(list(range(i, i + width)))
            i += width
        return sorted(groups, key=lambda g: self._key(vals[g[0]]),
                      reverse=True)

    def _assess(self):
        m = self._m
        self._vals, self._coeff = self._root_call(
            lambda: self._la.eig(self._h[:m, :m]))
        self.residuals = abs(self._h[m, :m] @ self._coeff)
        wanted = []
        for group in self._groups(self._vals):
            wanted.extend(group)
            if len(wanted) >= self.k:
                break
        # Relative Ritz residual, with a roundoff floor for zero eigenvalues.
        floor = np.finfo(float).eps*max(1., np.linalg.norm(self._h[:m, :m]))
        converged = self.residuals <= self._tol*np.maximum(abs(self._vals),
                                                          floor)
        self._selected = np.array([
            i for g in self._groups(self._vals) if g[0] in wanted
            and all(converged[g]) for i in g
        ], dtype=int)
        return len(wanted) >= self.k and all(converged[wanted])

    def _ordered_schur(self):
        t, q = self._la.schur(self._h[:self._m, :self._m], output='real')
        trexc = self._la.get_lapack_funcs('trexc', (t,))
        # Move whole 1x1/2x2 blocks; never split a complex conjugate pair.
        pos = 0
        ends = []
        while pos < len(t):
            blocks, j = [], pos
            while j < len(t):
                width = 2 if j + 1 < len(t) and t[j + 1, j] != 0 else 1
                z = self._la.eigvals(t[j:j + width, j:j + width])[0]
                blocks.append((self._key(z), j, width))
                j += width
            _, start, width = max(blocks, key=lambda b: b[0])
            if start != pos:
                t, q, info = trexc(t, q, start + 1, pos + 1)
                if info:
                    raise RuntimeError(f'LAPACK trexc failed: info={info}')
            pos += width
            ends.append(pos)
        return t, q, ends

    def _restart(self):
        m = self._m
        t, q, ends = self._root_call(self._ordered_schur)
        target = max(self.k + 1, m//2)
        eligible = [p for p in ends if self.k <= p < m]
        if not eligible:
            raise RuntimeError('No room to restart without splitting a pair; '
                               'increase ncv')
        p = min(eligible, key=lambda p: abs(p - target))
        residual = self._v[:, m].copy()
        coupling = self._h[m, :m] @ q[:, :p]
        retained = self._v[:, :m] @ q[:, :p]
        self._v.fill(0)
        self._v[:, :p] = retained
        self._v[:, p] = residual
        self._h.fill(0)
        self._h[:p, :p] = t[:p, :p]
        self._h[p, :p] = coupling
        self._m = p
        self.nrestarts += 1

    def _new_direction(self):
        # Continue beyond an invariant subspace (e.g. repeated eigenvalues).
        rank = self.comm.rank if self.comm is not None else 0
        rng = np.random.default_rng(4321 + rank + self.nops*104729)
        for _ in range(3):
            x = rng.standard_normal(self.nloc)
            for _ in range(2):
                x -= self._v[:, :self._m] @ self._sum(
                    self._v[:, :self._m].T @ x)
            norm = self._norm(x)
            if norm > 100*np.finfo(float).eps:
                self._v[:, self._m] = x/norm
                return
        raise RuntimeError('Unable to generate a direction after breakdown')

    def iterate(self, yloc=None):
        if self.done:
            if yloc is not None:
                raise ValueError('Session is already finished')
            return {'state': 'done', 'ido': 99}
        if self._pending:
            if yloc is None:
                raise ValueError('Pending operator request requires yloc')
            y = np.asarray(yloc)
            if y.shape != (self.nloc,) or np.iscomplexobj(y):
                raise ValueError('yloc must be a real local vector')
            y = np.array(y, dtype=float, copy=True)
            if self._sum(int(not np.isfinite(y).all())):
                raise ValueError('Operator result must be finite')
            j = self._m
            ynorm = self._norm(y)
            basis = self._v[:, :j + 1]
            for _ in range(2):
                h = self._sum(basis.T @ y)
                self._h[:j + 1, j] += h
                y -= basis @ h
            beta = self._norm(y)
            self._m += 1
            self.nops += 1
            self._pending = False
            breakdown = beta <= 100*np.finfo(float).eps*ynorm
            self._h[self._m, j] = 0 if breakdown else beta
            if not breakdown:
                self._v[:, self._m] = y/beta
            if breakdown or self._m == self.ncv:
                self.ncycles += 1
                converged = self._assess()
                if converged or self.ncycles >= self.maxiter:
                    self._finished = True
                    self.reason = 'converged' if converged else 'maxiter'
                    return {'state': 'done', 'ido': 99}
                if breakdown and self._m < self.ncv:
                    self._new_direction()
                else:
                    # An exact breakdown has zero residual coupling; a new
                    # orthogonal direction allows expansion after compression.
                    self._restart()
                    if breakdown:
                        self._new_direction()
        elif yloc is not None:
            raise ValueError('yloc supplied without an operator request')
        self._pending = True
        return {'state': 'need_op', 'ido': 1,
                'x': self._get_requested_x()}

    def extract(self, return_eigenvectors=True):
        if not self.done:
            raise RuntimeError('Session has not finished')
        if not self.nconv:
            raise RuntimeError(f'No converged eigenvalues ({self.reason})')
        vals = self._vals[self._selected].copy()
        if not return_eigenvectors:
            return vals
        # A complex matmul would promote the entire distributed real basis.
        basis = self._v[:, :self._m]
        coeff = self._coeff[:, self._selected]
        vecs = np.empty((self.nloc, self.nconv), dtype=complex)
        vecs.real = basis @ coeff.real
        vecs.imag = basis @ coeff.imag
        for j in range(vecs.shape[1]):
            vecs[:, j] /= self._norm(vecs[:, j])
        return vals, vecs

    def save_state(self, path, *, tcurr=None, nacptsteps=None, metadata=None,
                   version=1):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {name: getattr(self, name) for name in (
            'nloc', 'nglob', 'k', 'which', 'ncv', 'maxiter', '_tol', '_m',
            'nops', 'nrestarts', 'ncycles', '_pending', '_finished', 'reason',
            '_v', '_h', '_vals', '_coeff', 'residuals', '_selected')}
        payload.update(version=version, engine='krylov-schur',
                       comm_size=self.comm.size if self.comm is not None else 1,
                       comm_rank=self.comm.rank if self.comm is not None else 0)
        if tcurr is not None:
            payload['tcurr'] = tcurr
        if nacptsteps is not None:
            payload['nacptsteps'] = nacptsteps
        payload.update(metadata or {})
        tmp = path.with_suffix(path.suffix + '.tmp')
        with tmp.open('wb') as f:
            np.savez(f, **payload)
        tmp.replace(path)

    @classmethod
    def from_state(cls, path, *, comm=None):
        with np.load(path, allow_pickle=False) as data:
            if (int(data['version']) not in {1, 2} or
                    str(data['engine']) != 'krylov-schur'):
                raise ValueError('Unsupported Krylov-Schur checkpoint')
            size, rank = (comm.size, comm.rank) if comm is not None else (1, 0)
            if (int(data['comm_size']), int(data['comm_rank'])) != (size, rank):
                raise ValueError('Checkpoint requires the same MPI partition')
            s = cls(int(data['nloc']), int(data['nglob']), k=int(data['k']),
                    which=str(data['which']), ncv=int(data['ncv']),
                    tol=float(data['_tol']), maxiter=int(data['maxiter']),
                    comm=comm)
            for name in ('_m', 'nops', 'nrestarts', 'ncycles'):
                setattr(s, name, int(data[name]))
            for name in ('_pending', '_finished'):
                setattr(s, name, bool(data[name]))
            s.reason = str(data['reason'])
            for name in ('_v', '_h', '_vals', '_coeff', 'residuals', '_selected'):
                setattr(s, name, data[name].copy())
        return s


class KrylovSchurPlugin(BaseSolverPlugin):
    """Matrix-free stability analysis of the LNS time propagator."""

    name = 'krylovschur'
    systems = ['linear-navier-stokes', 'adjoint-linear-navier-stokes']
    formulations = ['std']
    dimensions = [2, 3]

    def __init__(self, intg, cfgsect):
        super().__init__(intg, cfgsect)
        self._comm, self._rank, self._root = get_comm_rank_root()
        self._session_cls = KrylovSchurRCISession
        self._k = self.cfg.getint(cfgsect, 'n-eigs')
        self._which = self.cfg.get(cfgsect, 'which', 'LM')
        self._ncv = self.cfg.getint(cfgsect, 'ncv', 0) or None
        self._tol = self.cfg.getfloat(cfgsect, 'eig-tol', 1e-6)
        self._maxiter = self.cfg.getint(cfgsect, 'maxiter', 0) or None
        self._init_mode = self.cfg.get(cfgsect, 'initial-vector', 'random')
        if self._init_mode not in {'current', 'random'}:
            raise ValueError('initial-vector must be current or random')
        self._sample_dt = self.cfg.getfloat(cfgsect, 'sample-dt')
        if not np.isfinite(self._sample_dt) or self._sample_dt <= 0:
            raise ValueError('sample-dt must be positive and finite')
        if self._sample_dt < max(math.ulp(intg.tcurr), math.ulp(intg.tend)):
            raise ValueError('sample-dt is below the resolution of the simulation clock')
        self._adaptive = intg.controller_name == 'pi'
        if self._sample_dt <= (intg.dtmin if self._adaptive else self.tol):
            raise ValueError('sample-dt must exceed the scheduler time tolerance')
        if self.cfg.getint('soln-filter', 'nsteps', 0):
            raise ValueError('Krylov-Schur requires soln-filter nsteps = 0')
        self._abort_when_done = self.cfg.getbool(cfgsect, 'abort-when-done', True)
        basedir = self.cfg.getpath(cfgsect, 'basedir', '.', abs=True)
        basename = self.cfg.get(cfgsect, 'basename')
        self._vals_path = os.path.join(basedir, f'{basename}_eigs.npy')
        self._resume = self.cfg.getbool(cfgsect, 'resume', False)
        self._write_dt = self.cfg.getfloat(cfgsect, 'dt-write', 0)
        self._state_write_every = self.cfg.getint(cfgsect, 'state-write-every', 0)
        if not math.isfinite(self._write_dt) or self._write_dt < 0:
            raise ValueError('dt-write must be finite and >= 0')
        if self._state_write_every < 0:
            raise ValueError('state-write-every must be >= 0')
        if self._write_dt and self._state_write_every:
            raise ValueError('Choose either dt-write or state-write-every')

        # A resumed propagator may already be partway to its next sample.
        if not (intg.isrestart and self._resume):
            self._sample_times = self._periodic_times(intg, intg.tcurr, self._sample_dt)
            self._next_sample = next(self._sample_times)
        if self._write_dt:
            clock_ulp = max(math.ulp(intg.tcurr), math.ulp(intg.tend))
            if self._write_dt <= intg.dtmin or self._write_dt < clock_ulp:
                raise ValueError('dt-write is below the scheduler time resolution')
            self._write_times = self._output_times(intg, self._write_dt)
            self._next_write = next(self._write_times)
        self._state_path = os.path.join(basedir,
                                       f'{basename}.state.rank{self._rank}.npz')
        self._ele_types = list(intg.system.ele_types)
        self._banks = intg.system.ele_banks
        self._convars = list(first(intg.system.ele_map.values()).convars)
        self._parts = []
        for etype, b in zip(self._ele_types, self._banks):
            shape = b[getattr(intg, '_idxcurr', 0)].ioshape
            self._parts.append((etype, shape, int(np.prod(shape))))
        layout = hashlib.sha256(repr(self._parts).encode())
        for etype in self._ele_types:
            layout.update(np.asarray(intg.system.mesh.eidxs.get(etype, []),
                                     dtype=np.int64).tobytes())
        self._layout = layout.hexdigest()
        self._nloc = sum(n for _, _, n in self._parts)
        self._nglob = int(self._comm.allreduce(self._nloc))
        self._vecs_writer = NativeWriter.from_integrator(intg, basedir,
                                                        basename, 'krylovschur')
        self._vecs_async_timeout = self.cfg.getfloat(cfgsect, 'async-timeout', 0)
        self._session = None
        self._done = False
        self._last_state_write_step = intg.nacptsteps

    def on_restart(self, intg):
        if self._resume:
            if not self._comm.allreduce(os.path.exists(self._state_path),
                                        op=mpi.LAND):
                raise RuntimeError('Krylov-Schur resume requires a checkpoint on every rank')
            self._restore_state(intg)
            self._sample_times = self._periodic_times(intg, self._next_sample, self._sample_dt)
            self._next_sample = next(self._sample_times)
        else:
            # Start a fresh basis at the snapshot time, before the first step.
            self(intg)

    def _pack_reg(self, ridx):
        arrays = [b[ridx].get().reshape(-1) for b in self._banks]
        return (np.concatenate(arrays).astype(np.float64, copy=False)
                if arrays else np.empty(0))

    def _set_stepper_vector(self, intg, xloc):
        ridx = getattr(intg, '_idxcurr', 0)
        off = 0
        for b, (_, shape, n) in zip(self._banks, self._parts):
            b[ridx].set(xloc[off:off + n].reshape(shape))
            off += n
        intg._invalidate_caches()
        if self._adaptive:
            # The previous error estimate belongs to a different Krylov vector.
            intg._dt = self.cfg.getfloat('solver-time-integrator', 'dt')
            intg._errprev = 1.0

    def _save_results(self, intg):
        vals, vecs = self._session.extract(return_eigenvectors=True)
        count = len(vals)
        if self._rank == self._root:
            np.save(self._vals_path, vals)
        shapes, eidxs, data = {}, {}, {}
        off = 0
        for etype, shape, n in self._parts:
            modes = []
            for j in range(count):
                v = vecs[off:off + n, j].reshape(shape).transpose(2, 1, 0)
                modes.extend((v.real, v.imag))
            data[etype] = np.concatenate(modes, axis=1)
            off += n
            if etype in intg.system.mesh.eidxs:
                shapes[etype] = (2*self.nvars*count, shape[0])
                eidxs[etype] = intg.system.mesh.eidxs[etype]
        self._vecs_writer.set_shapes_eidxs(shapes, eidxs)
        fields = [f'ev{j}_{part}_{v}' for j in range(count)
                  for part in ('real', 'imag') for v in self._convars]
        stats = Inifile()
        stats.set('data', 'fields', ','.join(fields))
        stats.set('data', 'prefix', 'krylovschur')
        for key, value in [('n-eigs', count), ('which', self._which),
                           ('eigensolver', 'krylov-schur'),
                           ('sample-dt', self._sample_dt),
                           ('eigenvalue-kind', 'propagator-multiplier')]:
            stats.set('krylovschur', key, value)
        for key in ('reason', 'nops', 'nrestarts'):
            stats.set('krylovschur', key, getattr(self._session, key))
        stats.set('krylovschur', 'residuals', ','.join(map(str,
                  self._session.converged_residuals)))
        intg.collect_stats(stats)
        metadata = ({**intg.cfgmeta, 'stats': stats.tostr(),
                     'mesh-uuid': intg.mesh_uuid}
                    if self._rank == self._root else None)
        sdata = intg.serialiser.serialise()
        if self._rank == self._root:
            metadata |= sdata
        self._vecs_writer.write(data, intg.tcurr, metadata,
                                self._vecs_async_timeout)

    def _make_initial_vector(self, intg):
        if self._init_mode == 'current':
            return self._pack_reg(getattr(intg, '_idxcurr', 0))
        rng = np.random.default_rng(1234 + self._rank)
        return rng.standard_normal(self._nloc)

    def _time_integration(self):
        """Effective settings of the numerical propagator stored in the basis."""
        sect = 'solver-time-integrator'
        settings = {k: self.cfg.get(sect, k) for k in ('controller', 'scheme')}
        numeric = ['dt', 'dt-min']
        if settings['controller'] == 'pi':
            settings['errest-norm'] = self.cfg.get(sect, 'errest-norm')
            numeric += ['atol', 'rtol', 'dt-max', 'pi-alpha', 'pi-beta',
                        'safety-fact', 'min-fact', 'max-fact']
        settings.update((k, self.cfg.getfloat(sect, k)) for k in numeric)
        return settings

    def _save_state(self, intg, at_sample):
        metadata = dict(plugin_engine='krylov-schur', sample_dt=self._sample_dt,
                        next_sample=self._next_sample, at_sample=at_sample,
                        time_integration=json.dumps(self._time_integration()),
                        mesh_uuid=str(intg.mesh_uuid), layout=self._layout)
        if self._adaptive and not at_sample:
            # The paired native snapshot holds the partially advanced field.
            metadata['pi_state'] = (intg._dt, intg._errprev)
        # Older plugins would restart a partial interval from the wrong field.
        self._session.save_state(
            self._state_path, tcurr=intg.tcurr, nacptsteps=intg.nacptsteps,
            metadata=metadata, version=1 if at_sample else 2)
        self._last_state_write_step = intg.nacptsteps

    def _restore_state(self, intg):
        error = None
        try:
            with np.load(self._state_path, allow_pickle=False) as data:
                saved_time = float(data['tcurr'])
                time_tol = (2*max(math.ulp(saved_time), math.ulp(intg.tcurr))
                            if 'time_integration' in data else self.tol)
                if (str(data['plugin_engine']) != 'krylov-schur' or
                        str(data['mesh_uuid']) != str(intg.mesh_uuid) or
                        str(data['layout']) != self._layout or
                        float(data['sample_dt']) != self._sample_dt or
                        not math.isclose(saved_time, intg.tcurr, rel_tol=0,
                                         abs_tol=time_tol)):
                    raise ValueError('operator, mesh, layout, or time mismatch')
                if (int(data['nloc']) != self._nloc or
                        int(data['nglob']) != self._nglob):
                    raise ValueError('DOF count mismatch')
                if (int(data['comm_size']) != self._comm.size or
                        int(data['comm_rank']) != self._rank):
                    raise ValueError('MPI partition mismatch')
                which = data['which'].item()
                if isinstance(which, bytes):
                    which = which.decode()
                if int(data['k']) != self._k or which != self._which:
                    raise ValueError('n-eigs or which mismatch')
                current = self._time_integration()
                if 'time_integration' in data:
                    saved = json.loads(str(data['time_integration']))
                    changed = sorted(k for k in current.keys() | saved.keys()
                                     if current.get(k) != saved.get(k))
                    if changed:
                        raise ValueError(f'Time integration changed: {", ".join(changed)}')
                elif current['controller'] != 'none':
                    # Checkpoints predating PI support used a fixed-step controller.
                    raise ValueError('Legacy checkpoint requires fixed-step integration')
                # Older files were written exclusively at sample boundaries.
                at_sample = bool(data.get('at_sample', True))
                self._next_sample = float(data.get('next_sample',
                                                   saved_time + self._sample_dt))
                if not (saved_time < self._next_sample <=
                        saved_time + self._sample_dt + max(self.tol, time_tol)):
                    raise ValueError('Invalid pending sample time')
                if self._adaptive and not at_sample:
                    pi_dt, pi_err = map(float, data['pi_state'])
                    if not (math.isfinite(pi_dt) and pi_dt > 0 and
                            math.isfinite(pi_err) and pi_err >= 0):
                        raise ValueError('Invalid checkpoint PI state')
        except Exception as exc:
            error = str(exc)
        errors = self._comm.allgather(error)
        if any(errors):
            raise RuntimeError(f'Krylov-Schur checkpoint mismatch: {errors}')
        self._session = self._session_cls.from_state(self._state_path,
                                                      comm=self._comm)
        self._done = self._session.done
        if self._done:
            if self._abort_when_done:
                intg.plugin_abort('Krylov-Schur checkpoint is already complete',
                                  successful=True)
        elif not self._session.needs_operator:
            raise RuntimeError('Checkpoint has no pending operator request')
        elif at_sample:
            self._set_stepper_vector(intg, self._session._get_requested_x())
        elif self._adaptive:
            intg._dt, intg._errprev = pi_dt, pi_err

    def _at_event(self, intg, target, name):
        roundoff = 2*max(math.ulp(target), math.ulp(intg.tcurr))
        tol = roundoff if self._adaptive else max(roundoff, self.tol)
        if name == 'checkpoint':
            # The stock controller can take a full dt-min for a short
            # remainder. Save the accepted field at its actual time.
            tol = intg.dtmin + roundoff
        if intg.tcurr < target - tol:
            return False
        if (self._adaptive or self._write_dt) and self._before_scheduled_time(intg, target):
            return False
        if intg.tcurr > target + tol:
            self._missed_event(intg, target, name)
        return True

    def __call__(self, intg):
        if self._done:
            return
        at_sample = self._at_event(intg, self._next_sample, 'sample')
        if at_sample:
            self._sample(intg)
        if self._write_dt and self._at_event(intg, self._next_write, 'checkpoint'):
            self._save_state(intg, at_sample)
            self._next_write = next(self._write_times)
        elif (at_sample and self._state_write_every and
              intg.nacptsteps - self._last_state_write_step >= self._state_write_every):
            self._save_state(intg, at_sample)

    def _sample(self, intg):
        if self._session is None:
            self._session = self._session_cls(
                self._nloc, self._nglob, k=self._k, which=self._which,
                ncv=self._ncv, tol=self._tol, maxiter=self._maxiter,
                v0=self._make_initial_vector(intg), comm=self._comm)
            out = self._session.iterate()
        else:
            out = self._session.iterate(
                self._pack_reg(getattr(intg, '_idxcurr', 0)))
        if self._rank == self._root:
            print(f'Krylov-Schur: time={intg.tcurr}, '
                  f'state={out["state"]}', flush=True)
        self._next_sample = next(self._sample_times)
        self._done = out['state'] == 'done'
        if self._done:
            self._save_results(intg)
            if self._abort_when_done:
                intg.plugin_abort(f'Krylov-Schur finished '
                                  f'({self._session.nconv} converged)',
                                  successful=True)
        else:
            self._set_stepper_vector(intg, out['x'])

    def _missed_event(self, intg, target, name):
        raise RuntimeError(f'Missed Krylov-Schur {name} at {target} '
                           f'(solver time {intg.tcurr}). Align output times '
                           'with sample-dt or reduce dt-min.')

    def finalise(self, intg):
        super().finalise(intg)
        self._vecs_writer.flush()
        # The scheduler can merge the final stop with a nearby writer event.
        if not self._done and not intg._abort and intg.tcurr >= intg.tlist[-1]:
            if self._next_sample <= intg.tend:
                self._missed_event(intg, self._next_sample, 'sample')
            if self._write_dt and self._next_write <= intg.tend:
                self._missed_event(intg, self._next_write, 'checkpoint')
