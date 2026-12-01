import numpy as np

from pyfr.mpiutil import get_comm_rank_root, mpi
from pyfr.solvers.alnavstokes.elements import AdjointLinearNavierStokesElements
from pyfr.solvers.alnavstokes.inters import (
    AdjointLinearNavierStokesBaseBCInters,
    AdjointLinearNavierStokesIntInters, AdjointLinearNavierStokesMPIInters
)
from pyfr.solvers.euler.elements import BaseFluidElements
from pyfr.solvers.lnavstokes.system import LinearNavierStokesSystem


class AdjointLinearNavierStokesSystem(LinearNavierStokesSystem):
    name = 'adjoint-linear-navier-stokes'
    elementscls = AdjointLinearNavierStokesElements
    intinterscls = AdjointLinearNavierStokesIntInters
    mpiinterscls = AdjointLinearNavierStokesMPIInters
    bbcinterscls = AdjointLinearNavierStokesBaseBCInters

    def __init__(self, backend, mesh, initsoln, nregs, cfg, serialiser):
        if any(s == 'solver-source-terms' or s.startswith('solver-plugin-source')
               for s in cfg.sections()):
            raise ValueError('Additional direct sources need an explicit adjoint')
        if cfg.getfloat('constants', 'gamma') <= 1:
            raise ValueError('Chu adjoint requires gamma > 1')
        if cfg.get('solver-interfaces', 'riemann-solver') != 'rusanov':
            raise ValueError('Continuous adjoint requires the Rusanov flux')
        super().__init__(backend, mesh, initsoln, nregs, cfg, serialiser)

    def _init_baseflow_cache(self):
        # Input is a native conservative NS solution, not an adjoint state.
        cons = self._get_baseflow_soln()
        primitive = [np.asarray(BaseFluidElements.con_to_pri(
            cons[e].swapaxes(0, 1), self.cfg)).swapaxes(0, 1)
            for e in self.ele_types]
        comm, *_ = get_comm_rank_root()
        valid = all(np.isfinite(p).all() and (p[:, 0] > 0).all() and
                    (p[:, -1] > 0).all() for p in primitive)
        if not comm.allreduce(valid, op=mpi.LAND):
            raise ValueError('Adjoint requires finite, positive base density/pressure')
        breg = 1 if self.nregs > 1 else 0
        saved = self.ele_scal_upts(0) if breg == 0 else None
        for bank, p in zip(self.ele_banks, primitive):
            bank[breg].set(p)
        self.preproc(0., breg)
        self.compute_grads_baseflow(0., breg)
        gradients = [g.get() for g in self.eles_vect_upts]
        for i, etype in enumerate(self.ele_types):
            p, g = primitive[i], gradients[i]
            m0 = self._m0[etype]
            self.baseflow_upts[i].set(p)
            self.baseflow_grad_upts[i].set(g)
            self.baseflow_fpts[i].set(np.einsum('ij,jkl->ikl', m0, p))
            self.baseflow_grad_fpts[i].set(np.einsum('ij,ljkm->likm', m0, g))
        self.backend.wait()
        if saved is not None:
            for bank, p in zip(self.ele_banks, saved):
                bank[0].set(p)
