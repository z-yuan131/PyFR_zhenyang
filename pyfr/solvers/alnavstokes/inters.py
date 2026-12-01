from pyfr.solvers.baseadvecdiff import BaseAdvectionDiffusionBCInters
from pyfr.solvers.navstokes.inters import TplargsMixin
from pyfr.solvers.lnavstokes.inters import (
    BaseflowBCInters, LinearNavierStokesIntInters,
    LinearNavierStokesMPIInters
)


class AdjointLinearNavierStokesIntInters(LinearNavierStokesIntInters):
    _kprefix = 'pyfr.solvers.alnavstokes.kernels'


class AdjointLinearNavierStokesMPIInters(LinearNavierStokesMPIInters):
    _kprefix = 'pyfr.solvers.alnavstokes.kernels'


class AdjointLinearNavierStokesBaseBCInters(
        TplargsMixin, BaseflowBCInters, BaseAdvectionDiffusionBCInters):
    cflux_state = None
    _kprefix = 'pyfr.solvers.alnavstokes.kernels'

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._tplargs.update(bctype=self.type, bccfluxstate=self.cflux_state)
        self._be.pointwise.register(f'{self._kprefix}.bcconu')
        self._be.pointwise.register(f'{self._kprefix}.bccflux')
        self.kernels['con_u'] = lambda: self._be.kernel(
            'bcconu', tplargs=self._tplargs, dims=[self.ninterfpts],
            extrns=self._external_args, ulin=self._scal_lhs,
            ulout=self._comm_lhs, nlin=self._pnorm_lhs,
            **self._external_vals)
        self.kernels['comm_flux'] = lambda: self._be.kernel(
            'bccflux', tplargs=self._tplargs, dims=[self.ninterfpts],
            extrns=self._external_args, ul=self._scal_lhs,
            gradul=self._vect_lhs, nl=self._pnorm_lhs, artviscl=self._artvisc_lhs,
            **self._external_vals)


class AdjointLinearNavierStokesAdiaWallBCInters(
        AdjointLinearNavierStokesBaseBCInters):
    type = 'no-slp-adia-wall'
    cflux_state = 'ghost-imperm'


class AdjointLinearNavierStokesCharBCInters(
        AdjointLinearNavierStokesBaseBCInters):
    type = 'char-riem-inv'
    cflux_state = 'ghost'

    def __init__(self, be, lhs, elemap, cfgsect, cfg, bccomm):
        super().__init__(be, lhs, elemap, cfgsect, cfg, bccomm)
        # Only homogeneous adjoint incoming characteristics are supported.
        for name in ('rho', 'u', 'v', 'w', 'p'):
            if self.cfg.hasopt(cfgsect, name):
                if self.cfg.getfloat(cfgsect, name) != 0:
                    raise ValueError('Adjoint characteristic data must be zero')
