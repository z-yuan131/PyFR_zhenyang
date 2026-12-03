from pyfr.solvers.alnavstokes.elements import AdjointLinearNavierStokesElements
from pyfr.solvers.alnavstokes.inters import (
    AdjointLinearNavierStokesBaseBCInters,
    AdjointLinearNavierStokesIntInters, AdjointLinearNavierStokesMPIInters
)
from pyfr.solvers.alnavstokes.sponge import validate_scalar_sponge
from pyfr.solvers.lnavstokes.system import LinearNavierStokesSystem


class AdjointLinearNavierStokesSystem(LinearNavierStokesSystem):
    name = 'adjoint-linear-navier-stokes'
    elementscls = AdjointLinearNavierStokesElements
    intinterscls = AdjointLinearNavierStokesIntInters
    mpiinterscls = AdjointLinearNavierStokesMPIInters
    bbcinterscls = AdjointLinearNavierStokesBaseBCInters

    def __init__(self, backend, mesh, initsoln, nregs, cfg, serialiser):
        if 'solver-source-terms' in cfg.sections():
            raise ValueError('Additional direct sources need an explicit adjoint')
        if 'solver-plugin-source' in cfg.sections():
            convars = self.elementscls.convars(mesh.ndims, cfg)
            validate_scalar_sponge(cfg, 'solver-plugin-source', convars,
                                   mesh.ndims)
        if cfg.getfloat('constants', 'gamma') <= 1:
            raise ValueError('Chu adjoint requires gamma > 1')
        if cfg.get('solver-interfaces', 'riemann-solver') != 'rusanov':
            raise ValueError('Continuous adjoint requires the Rusanov flux')
        super().__init__(backend, mesh, initsoln, nregs, cfg, serialiser)
