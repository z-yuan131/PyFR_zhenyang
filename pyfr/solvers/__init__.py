from pyfr.integrators import get_integrator
from pyfr.solvers.alnavstokes import AdjointLinearNavierStokesSystem
from pyfr.solvers.aceuler import ACEulerSystem
from pyfr.solvers.acnavstokes import ACNavierStokesSystem
from pyfr.solvers.base import BaseSystem
from pyfr.solvers.euler import EulerSystem
from pyfr.solvers.lnavstokes import LinearNavierStokesSystem
from pyfr.solvers.navstokes import NavierStokesSystem
from pyfr.util import subclass_where


def get_solver(backend, mesh, initsoln, cfg):
    systemcls = subclass_where(BaseSystem, name=cfg.get('solver', 'system'))

    # Combine with an integrator to yield the solver
    return get_integrator(backend, systemcls, mesh, initsoln, cfg)
