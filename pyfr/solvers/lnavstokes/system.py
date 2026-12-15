import h5py
import numpy as np

from pyfr.cache import memoize
from pyfr.mpiutil import get_comm_rank_root, mpi
from pyfr.readers.native import NativeReader
from pyfr.shapes import BaseShape
from pyfr.solvers.baseadvecdiff import BaseAdvectionDiffusionSystem
from pyfr.solvers.lnavstokes.elements import LinearNavierStokesElements
from pyfr.solvers.lnavstokes.inters import (LinearNavierStokesBaseBCInters,
                                            LinearNavierStokesIntInters,
                                            LinearNavierStokesMPIInters,
                                            average_baseflow_faces)
from pyfr.solvers.navstokes.elements import NavierStokesElements
from pyfr.util import subclass_where


class LinearNavierStokesSystem(BaseAdvectionDiffusionSystem):
    name = 'linear-navier-stokes'
    elementscls = LinearNavierStokesElements
    intinterscls = LinearNavierStokesIntInters
    mpiinterscls = LinearNavierStokesMPIInters
    bbcinterscls = LinearNavierStokesBaseBCInters

    def __init__(self, backend, mesh, initsoln, nregs, cfg, serialiser):
        if cfg.hasopt('solver', 'eddy-viscosity'):
            if not 0 < cfg.getfloat('constants', 'Prt', 0.9) < np.inf:
                raise ValueError('Prt must be finite and positive')
            self._eddy_scale = cfg.getfloat('solver', 'eddy-viscosity-scale', 1)
            if not 0 <= self._eddy_scale < np.inf:
                raise ValueError('Expected finite nonnegative eddy viscosity scale')

        self.baseflow_upts = []
        self.baseflow_fpts = []
        self.baseflow_qpts = []
        self.baseflow_grad_upts = []
        self.baseflow_grad_fpts = []
        self.baseflow_grad_qpts = []

        super().__init__(backend, mesh, initsoln, nregs, cfg, serialiser)

    def commit(self):
        # Build kernels once; they bind to placeholder matrices.
        super().commit()

        # Fill placeholders using this system pipeline.
        self._init_baseflow_cache()
        average_baseflow_faces(self)

    def _load_eles(self, mesh, initsoln, nregs, nonce):
        eles, elemap = super()._load_eles(mesh, initsoln, nregs, nonce)

        # Cache interpolation operators needed after BaseSystem.commit()
        # deletes self.ele_map.
        self._m0 = {etype: ele.basis.m0 for etype, ele in elemap.items()}
        self._m7 = {etype: ele.basis.m7 for etype, ele in elemap.items()
                    if 'flux' in ele.antialias}
        self._bases = {etype: (type(ele.basis), ele.basis.upts)
                       for etype, ele in elemap.items()}

        self._alloc_baseflow_placeholders(elemap, nonce)
        return eles, elemap

    def _alloc_baseflow_placeholders(self, elemap, nonce):
        ndims = self.ndims
        for ele in elemap.values():
            nupts, nvars, neles = ele.nupts, ele.nvars, ele.neles
            nfpts = ele.nfpts

            def alloc(npts, name):
                state = self.backend.matrix(
                    (npts, ele.nbase, neles), tags={'align'},
                    extent=nonce + 'baseflow_' + name
                )
                grad = self.backend.matrix(
                    (ndims, npts, nvars, neles), tags={'align'},
                    extent=nonce + 'baseflow_grad_' + name
                )
                return state, grad

            ub_u, gb_u = alloc(nupts, 'upts')
            ub_f, gb_f = alloc(nfpts, 'fpts')
            if 'flux' in ele.antialias:
                ub_q, gb_q = alloc(ele.nqpts, 'qpts')
                self.baseflow_qpts.append(ub_q)
                self.baseflow_grad_qpts.append(gb_q)
                ele._baseflow_qpts = ub_q
                ele._baseflow_grad_qpts = gb_q

            self.baseflow_upts.append(ub_u)
            self.baseflow_fpts.append(ub_f)
            self.baseflow_grad_upts.append(gb_u)
            self.baseflow_grad_fpts.append(gb_f)

            # Expose baseflow storage on elements for inter getter methods.
            ele._baseflow_upts = ub_u
            ele._baseflow_fpts = ub_f
            ele._baseflow_grad_upts = gb_u
            ele._baseflow_grad_fpts = gb_f

            # Source kernels run at solution points.
            ele._set_external(
                'ub', f'in fpdtype_t[{ele.nbase}]', value=ub_u
            )
            ele._set_external(
                'gb', f'in fpdtype_t[{ndims}][{nvars}]', value=gb_u
            )

    @memoize
    def _compute_grads_graph_baseflow(self, uinbank):
        m = self._mpireqs
        k, *_ = self._get_kernels(uinbank, None)

        def deps(dk, *names):
            return self._kdeps(k, dk, *names)

        g1 = self.backend.graph()
        g1.add_mpi_reqs(m['scal_fpts_recv'])

        # Interpolate solution to flux points
        g1.add_all(k['eles/disu'])

        # Pack/send to MPI neighbors
        g1.add_all(k['mpiint/scal_fpts_pack'], deps=k['eles/disu'])
        for send, pack in zip(m['scal_fpts_send'], k['mpiint/scal_fpts_pack']):
            g1.add_mpi_req(send, deps=[pack])

        for l in k['eles/copy_fpts']:
            g1.add(l, deps=deps(l, 'eles/disu'))
        kdeps = k['eles/copy_fpts'] or k['eles/disu']
        g1.add_all(k['iint/con_u'], deps=kdeps)

        # Boundary conditions for the base field differ from perturbation BCs.
        g1.add_all(k['bcint/con_ub'], deps=kdeps)

        # Partial corrected gradient
        g1.add_all(k['eles/tgradpcoru_upts'])
        g1.commit()

        g2 = self.backend.graph()

        # MPI con_u
        g2.add_all(k['mpiint/scal_fpts_unpack'])
        for l in k['mpiint/con_u']:
            g2.add(l, deps=deps(l, 'mpiint/scal_fpts_unpack'))

        # Corrected gradient + physical gradient
        g2.add_all(k['eles/tgradcoru_upts'], deps=k['mpiint/con_u'])
        for l in k['eles/gradcoru_u']:
            g2.add(l, deps=deps(l, 'eles/tgradcoru_upts'))

        g2.commit()

        return g1, g2

    def compute_grads_baseflow(self, t, uinbank):
        self._prepare_kernels(t, uinbank, None)
        for graph in self._compute_grads_graph_baseflow(uinbank):
            self.backend.run_graph(graph)

    def evalsrcmacros(self, uinoutbank):
        # Multigrid can evaluate sources separately from the normal RHS graph.
        if kernels := self._kernels.get(('eles/volsource', uinoutbank, None)):
            self.compute_grads(0., uinoutbank)
            self.backend.run_kernels(kernels)
        super().evalsrcmacros(uinoutbank)

    def _init_baseflow_cache(self):
        cons, eddy = self._get_baseflow_soln()
        breg = 1 if self.nregs > 1 else 0
        saved = self.ele_scal_upts(0) if breg == 0 else None

        for etype, bank in zip(self.ele_types, self.ele_banks):
            bank[breg].set(cons[etype])
        self.compute_grads_baseflow(0., breg)

        # The DNS polynomial and its FR gradient are conservative. Interpolate
        # both to the evaluation points before applying the ideal-gas chain rule.
        for i, etype in enumerate(self.ele_types):
            u = cons.pop(etype)
            mut = eddy.pop(etype, None)
            g = self.eles_vect_upts[i].get()
            targets = [
                (self.baseflow_upts[i], self.baseflow_grad_upts[i], None),
                (self.baseflow_fpts[i], self.baseflow_grad_fpts[i], self._m0[etype])
            ]
            if etype in self._m7:
                targets.append((self.baseflow_qpts[i], self.baseflow_grad_qpts[i],
                                self._m7[etype]))
            for ub, gb, interp in targets:
                pri, pgrad = self._baseflow_primitives(u, g, self.cfg, interp)
                if mut is not None:
                    # Interpolating a positive nodal field may undershoot at
                    # quadrature and face points. Keep the closure dissipative.
                    mt = mut if interp is None else np.maximum(interp @ mut, 0)
                    pri = np.concatenate((pri, mt[:, None, :]), axis=1)
                ub.set(pri)
                gb.set(pgrad)
                del pri, pgrad

        self.backend.wait()
        if saved is not None:
            for bank, state in zip(self.ele_banks, saved):
                bank[0].set(state)

    @staticmethod
    def _baseflow_primitives(state, grad, cfg, interp=None):
        if interp is not None:
            state = np.einsum('ij,jve->ive', interp, state, optimize=True)
            grad = np.einsum('ij,djve->dive', interp, grad, optimize=True)

        cons = state.swapaxes(0, 1)
        if not (cons[0] > 0).all():
            raise ValueError('Base density must be positive at evaluation points')
        pri = np.asarray(NavierStokesElements.con_to_pri(cons, cfg))
        if not np.isfinite(pri).all() or not (pri[-1] > 0).all():
            raise ValueError('Base state requires finite values and positive pressure')
        pgrad = NavierStokesElements.grad_con_to_pri(
            cons, np.moveaxis(grad, 2, 0), cfg
        )
        return pri.swapaxes(0, 1), np.asarray(pgrad).transpose(1, 2, 0, 3)

    def _read_eddy_viscosity(self, reader):
        if not self.cfg.hasopt('solver', 'eddy-viscosity'):
            return {}

        comm, *_ = get_comm_rank_root()
        path = self.cfg.getpath('solver', 'eddy-viscosity', abs=True)
        order = self.cfg.getint('solver', 'order')
        eddy = {}
        with h5py.File(path, 'r') as f:
            if ('mesh-uuid' not in f or
                    f['mesh-uuid'].asstr()[()] != self.mesh.uuid):
                raise ValueError('Frozen eddy viscosity mesh UUID mismatch')

            # Use the same distributed element read as the native base flow,
            # including types for which this rank owns no elements.
            for etype, scatter in reader.escatter.items():
                key = f'eddy/p{order}-{etype}'
                pts = subclass_where(BaseShape, name=etype)(None, self.cfg).upts
                shape = (len(reader.f[f'eles/{etype}']), len(pts))
                if key not in f or f[key].shape != shape:
                    raise ValueError(f'Expected eddy viscosity {key} shaped {shape}')
                ds = f[key]
                if not np.array_equal(ds.attrs.get('pts'), pts):
                    raise ValueError(f'Wrong eddy viscosity solution points in {key}')
                mt = scatter(ds).T
                valid = (mt >= 0).all()
                mt = self._eddy_scale*mt
                valid &= np.isfinite(mt).all()
                if not comm.allreduce(bool(valid), op=mpi.LAND):
                    raise ValueError('Expected finite nonnegative eddy viscosity')
                if scatter.cnt:
                    eddy[etype] = mt
        return eddy

    def _get_baseflow_soln(self):
        path = self.cfg.getpath('solver', 'baseflow-soln', abs=True)
        reader = NativeReader(self.mesh.fname, self.mesh.pname, construct_con=False)
        try:
            eddy = self._read_eddy_viscosity(reader)
            soln = reader.load_soln(path)
        finally:
            reader.close()

        fields = soln['stats'].get('data', 'fields').split(',')
        required = NavierStokesElements.convars(self.ndims, self.cfg)
        if any(f not in fields for f in required):
            raise ValueError(f'Base flow needs conservative fields {required}')
        indices = [fields.index(f) for f in required]

        base = {}
        for etype, (basiscls, upts) in self._bases.items():
            state = soln.pop(etype)
            if fields != required:
                state = state[:, indices, :]

            basis = basiscls(None, soln['config'])
            if not np.array_equal(basis.upts, upts):
                interp = basis.ubasis.nodal_basis_at(upts)
                state = np.einsum('ij,jve->ive', interp, state, optimize=True)

            base[etype] = state

        return base, eddy
