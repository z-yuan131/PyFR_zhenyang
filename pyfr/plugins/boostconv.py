"""BoostConv residual recombination for a nonlinear PyFR time-stepper.

Citro et al., J. Comput. Phys. 344 (2017), doi:10.1016/j.jcp.2017.04.081.
See also https://cplcode.net/Applications/Numerical/BoostConv/BoostConv.pdf.
"""

import math

import numpy as np

from pyfr.mpiutil import get_comm_rank_root, mpi, scal_coll
from pyfr.plugins.base import BaseSolverPlugin, init_csv
from pyfr.plugins.writer import WriterPlugin


class BoostConvHistory:
    """FIFO pairs of residual differences V and corrections W = U - V.

    Store only the local portion of each vector. The small Gram matrix is
    updated one row and column at a time as the oldest pair is replaced.
    """

    def __init__(self, comm, nlocal, history, rcond):
        if history < 1:
            raise ValueError('BoostConv history must be positive')
        if not 0 < rcond < 1:
            raise ValueError('BoostConv rcond must be between zero and one')

        self.comm = comm
        self.rcond = rcond
        self.v = np.empty((history, nlocal))
        self.w = np.empty_like(self.v)
        self.gram = np.empty((history, history))
        self.clear()

    def clear(self):
        self.size = self.slot = self.rank = 0

    def _solve(self, rhs):
        gram = self.gram[:self.size, :self.size]
        if not (np.isfinite(gram).all() and np.isfinite(rhs).all()):
            return None, 0

        # Normalize the columns for the solve so that small, recent secants
        # can resolve slow modes even when early transients were large.
        norms = np.sqrt(np.diag(gram))
        scale = np.zeros_like(norms)
        np.divide(1., norms, out=scale, where=norms > norms.max()*1e-15)
        scaled = (scale[:, None]*gram)*scale
        try:
            eigs, basis = np.linalg.eigh(scaled)
        except np.linalg.LinAlgError:
            return None, 0

        # The Gram eigenvalues are squared singular values.
        cutoff = max(self.rcond**2, self.size*np.finfo(float).eps)
        keep = eigs > max(0., eigs[-1])*cutoff
        q = basis[:, keep]
        coeff = scale*(q @ ((q.T @ (scale*rhs))/eigs[keep]))
        return coeff, int(keep.sum())

    def correction(self, previous, step, residual):
        """Return the additive correction to the raw time-stepper prediction."""
        i = self.slot
        self.slot = (i + 1) % len(self.v)
        self.size = n = min(self.size + 1, len(self.v))
        np.subtract(previous, residual, out=self.v[i])
        np.subtract(step, self.v[i], out=self.w[i])

        # All ranks contribute to the same least-squares problem.
        products = np.empty((2, n))
        np.dot(self.v[:n], self.v[i], out=products[0])
        np.dot(self.v[:n], residual, out=products[1])
        self.comm.Allreduce(mpi.IN_PLACE, products, op=mpi.SUM)
        self.gram[i, :n] = self.gram[:n, i] = products[0]

        result = self._solve(products[1]) if self.comm.rank == 0 else None
        coeff, self.rank = self.comm.bcast(result, root=0)
        if coeff is None:
            raise RuntimeError('BoostConv least-squares solve failed')
        return coeff @ self.w[:n]


def _absmax(v):
    # Avoid a full vector temporary for the distributed infinity norm.
    peak = np.maximum(abs(v.min(initial=0.)), abs(v.max(initial=0.)))
    # Neither Python max nor MPI.MAX reliably propagates a NaN.
    return peak if np.isfinite(peak) else np.inf


class BoostConvPlugin(BaseSolverPlugin):
    name = 'boostconv'
    systems = ['navier-stokes', 'euler']
    formulations = ['std']
    dimensions = [2, 3]

    def __init__(self, intg, cfgsect):
        super().__init__(intg, cfgsect)
        self._comm, self._rank, self._root = get_comm_rank_root()
        sections = self.cfg.sections()
        if 'solver-plugin-sfd' in sections:
            raise ValueError('Use BoostConv and SFD in separate runs')
        # A writer ahead of this plugin would save the uncorrected prediction.
        before = sections[:sections.index(cfgsect)]
        if any(s.startswith('soln-plugin-writer') for s in before):
            raise ValueError('Place BoostConv before solution writers')

        interval = self.cfg.getfloat(cfgsect, 'sample-dt')
        resolution = max(intg.dtmin, math.ulp(intg.tcurr), math.ulp(intg.tend))
        if not math.isfinite(interval) or interval <= resolution:
            raise ValueError('BoostConv sample-dt is too small or non-finite')
        self._stop = self.cfg.getfloat(cfgsect, 'stop-tol', 0)
        self._rhs_tol = self.cfg.getfloat(cfgsect, 'rhs-tol', self._stop)
        tols = self._stop, self._rhs_tol
        if not all(math.isfinite(x) and x >= 0 for x in tols):
            raise ValueError('Expected finite nonnegative BoostConv tolerances')

        # Use the same physical time map even when RK45 changes its step size.
        self._times = self._periodic_times(intg, intg.tcurr, interval)
        next(self._times)  # The initial field is the seed, never a residual.
        self._target = next(self._times)
        self._banks = intg.system.ele_banks
        self._parts = []
        offset = 0
        for bank in self._banks:
            shape = bank[0].ioshape
            end = offset + math.prod(shape)
            self._parts.append((slice(offset, end), shape))
            offset = end
        self._history = BoostConvHistory(
            self._comm, offset, self.cfg.getint(cfgsect, 'history', 20),
            self.cfg.getfloat(cfgsect, 'rcond', 1e-6)
        )
        self._state = None
        self._previous = None
        if self._rank == self._root:
            header = ('t,raw_inf,rhs_inf,history,rank,correction_inf,'
                      'step_inf,status')
            self._csv = init_csv(self.cfg, cfgsect, header, nflush=1)

    def _pack(self, intg):
        # Reuse the host copy cached by PyFR for the subsequent RHS check.
        field = np.empty(self._history.v.shape[1])
        for values, (part, shape) in zip(intg.soln, self._parts):
            field[part].reshape(shape)[:] = values
        return field

    def _install(self, intg, field):
        for bank, (part, shape) in zip(self._banks, self._parts):
            bank[intg._idxcurr].set(field[part].reshape(shape))
        intg._invalidate_caches()
        if intg.controller_name == 'pi':
            # A correction changes the state underlying the PI error history.
            intg._dt = self.cfg.getfloat('solver-time-integrator', 'dt')
            intg._errprev = 1.

    def _physical(self, field):
        # Check density and internal energy of the conservative state before
        # committing an extrapolation. A bad point rejects it on every rank.
        valid = np.isfinite(field).all()
        if valid:
            for part, shape in self._parts:
                q = field[part].reshape(shape)
                rho = q[:, 0]
                mom = q[:, 1:-1]
                kinetic = .5*np.einsum('ijk,ijk->ik', mom, mom)
                if (rho <= 0).any() or not (rho*q[:, -1] > kinetic).all():
                    valid = False
                    break
        return scal_coll(self._comm.Allreduce, int(valid), op=mpi.MIN)

    def on_restart(self, intg):
        # A native snapshot provides a new seed, without any old secant pairs.
        self._history.clear()
        self._previous = None
        self._state = self._pack(intg)

    def __call__(self, intg):
        if self._state is None:
            self._state = self._pack(intg)
            return
        if self._before_scheduled_time(intg, self._target):
            return
        if intg.tcurr > self._target + intg.dtmin + 2*math.ulp(intg.tcurr):
            raise RuntimeError(f'Missed BoostConv sample at t={self._target}')
        self._target = next(self._times)

        # x is the last corrected state. The unmodified prediction is F_T(x).
        pred = self._pack(intg)
        if not self._physical(pred):
            intg.plugin_abort('Nonphysical BoostConv time-stepper prediction')
            return
        residual = pred - self._state
        rhs = max((_absmax(a) for a in intg.dt_soln), default=0.)
        norms = np.array([_absmax(residual), rhs], dtype=float)
        self._comm.Allreduce(mpi.IN_PLACE, norms, op=mpi.MAX)
        raw, rhs = norms
        if not np.isfinite(norms).all():
            intg.plugin_abort('Non-finite BoostConv residual')
            return

        # A periodic return can have a tiny map residual and a large spatial
        # RHS. Test both on the actual prediction before modifying the field.
        history = self._history
        if raw < self._stop and (not self._rhs_tol or rhs < self._rhs_tol):
            if self._rank == self._root:
                self._csv(intg.tcurr, raw, rhs, history.size, history.rank,
                          0., raw, 'converged')
            for plugin in intg.plugins:
                if isinstance(plugin, WriterPlugin):
                    plugin.write_now(intg)
            intg.plugin_abort(f'BoostConv converged at t={intg.tcurr:.12g}, '
                              f'raw_inf={raw:.6g}, rhs_inf={rhs:.6g}',
                              successful=True)
            return

        state = pred
        status = 'initial'
        correction = 0.
        if self._previous is not None:
            delta = history.correction(*self._previous, residual)
            trial = (pred + delta).astype(intg.backend.fpdtype, copy=False)
            if self._physical(trial):
                state = trial
                correction = _absmax(delta)
                self._install(intg, state)
                status = 'boosted'
            else:
                history.clear()
                status = 'rejected'

        # Keep the actual increment, including any rejection or casting.
        step = state - self._state
        self._previous = residual, step
        self._state = state
        changes = np.array([correction, _absmax(step)], dtype=float)
        self._comm.Allreduce(mpi.IN_PLACE, changes, op=mpi.MAX)
        if self._rank == self._root:
            self._csv(intg.tcurr, raw, rhs, history.size, history.rank,
                      *changes, status)

    def finalise(self, intg):
        if self._rank == self._root:
            self._csv.outf.close()
