"""Damped, inexact Newton iterations on the nonlinear spatial RHS."""

import math
from typing import NamedTuple

import numpy as np

from pyfr.integrators.std._newtongmres import gmres


class NewtonStep(NamedTuple):
    iteration: int
    rhs_inf: float
    rhs_rms: float
    pseudo_dt: float
    alpha: float
    gmres_iters: int
    gmres_relres: float
    gmres_status: str
    status: str


def absmax(x):
    v = np.maximum(abs(x.min(initial=0.)), abs(x.max(initial=0.)))
    return float(v) if np.isfinite(v) else math.inf


class NewtonSolver:
    """Rank-local vectors, global norms and globally synchronized decisions.

    rhs(q) returns a fresh vector, or None on *all* ranks for invalid states.
    precon(q, shift) builds a fixed right preconditioner for one linear solve.
    """

    def __init__(self, cfg, reduce_sum, reduce_max):
        self.sum = reduce_sum
        self.max = reduce_max
        sec = 'solver-newton-krylov'
        self.tol = cfg.getfloat(sec, 'rhs-tol', 1e-6)
        self.eps = cfg.getfloat(sec, 'fd-eps', 1e-7)
        self.dt = cfg.getfloat(sec, 'pseudo-dt', 1.)
        self.dtmax = cfg.getfloat(sec, 'pseudo-dt-max', 1e5)
        self.growth = cfg.getfloat(sec, 'pseudo-growth', 1.5)
        self.maxiter = cfg.getint(sec, 'maxiter', 100)
        self.retries = cfg.getint(sec, 'max-retries', 3)
        self.backtracks = cfg.getint(sec, 'max-backtracks', 10)
        self.restart = cfg.getint(sec, 'gmres-restart', 20)
        self.inner = cfg.getint(sec, 'gmres-maxiter', 40)
        self.rtol = cfg.getfloat(sec, 'gmres-rtol', 0.1)

        if not (0 < self.tol < math.inf and 0 < self.eps < 1 and
                0 <= self.dt <= self.dtmax < math.inf and self.dtmax > 0 and
                1 < self.growth < math.inf and 0 < self.rtol < 1 and
                min(self.maxiter, self.restart, self.inner) > 0 and
                min(self.backtracks, self.retries) >= 0):
            raise ValueError('Invalid Newton–Krylov tolerances or iteration limits')

    def _norms(self, r, ndofs):
        peak = self.max(absmax(r))
        if not math.isfinite(peak):
            return math.inf, math.inf
        return peak, math.sqrt(self.sum(np.array([r @ r]))[0]/ndofs)

    def _linear(self, q, r, shift, rhs, precon):
        # R = dq/dt. Solve (shift I - R') P y = R, then take delta = P y.
        # At zero shift this is the usual Newton correction. Scale the
        # perturbation *after* right preconditioning, including at restarts.
        apply = precon(q, shift)
        eps = self.eps*max(1., self.max(absmax(q)))

        def matvec(v):
            d = apply(v)
            size = self.max(absmax(d))
            if not size:
                return np.zeros_like(d)
            if not math.isfinite(size):
                return np.full_like(d, np.nan)

            h = eps/size
            for _ in range(4):
                probe = h*d
                probe += q
                fp = rhs(probe)
                del probe
                if fp is not None and math.isfinite(self.max(absmax(fp))):
                    fp -= r
                    fp /= -h
                    if shift:
                        fp += shift*d
                    return fp
                h *= 0.1
            return np.full_like(d, np.nan)

        result = gmres(matvec, r, self.sum, restart=self.restart,
                       maxiter=self.inner, rtol=self.rtol)
        return apply(result.x), result

    def _line_search(self, q, rms, delta, rhs, ndofs):
        # Require sufficient decrease of the unshifted global residual even
        # when GMRES stopped early. Check the actual trial against the
        # infinity norm tolerance independently of the merit function.
        for j in range(self.backtracks + 1):
            alpha = 0.5**j
            trial = alpha*delta
            trial += q
            ft = rhs(trial)
            if ft is None:
                continue
            p, s = self._norms(ft, ndofs)
            if math.isfinite(s) and (p < self.tol or s <= (1 - 1e-4*alpha)*rms):
                return trial, ft, p, s, alpha

    def solve(self, q, rhs, precon, report):
        """Report only accepted states, including on failure or retry."""
        ndofs = self.sum(np.array([float(q.size)]))[0]
        r = rhs(q)
        if r is None or not ndofs:
            raise ValueError('Nonphysical or empty Newton initial state')
        peak, rms = self._norms(r, ndofs)
        if not math.isfinite(rms):
            raise ValueError('Nonfinite initial Newton residual')

        status = 'converged' if peak < self.tol else 'initial'
        step = NewtonStep(0, peak, rms, 0., 0., 0, 0., 'none', status)
        report(step, q, r)
        if status == 'converged':
            return step

        dt, failures = self.dt, 0
        for iteration in range(1, self.maxiter + 1):
            shift = 1/dt if dt else 0.
            delta, lin = self._linear(q, r, shift, rhs, precon)
            accepted = None
            if lin.reason != 'nonfinite':
                accepted = self._line_search(q, rms, delta, rhs, ndofs)

            used_dt, alpha = dt, 0.
            if accepted is not None:
                q, r, peak, rms, alpha = accepted
                status = 'accepted'
                failures = 0
                if dt:
                    dt *= self.growth if alpha == 1 else max(0.25, alpha)
                    if dt > self.dtmax:
                        dt = 0.
            elif dt and failures < self.retries:
                # A smaller pseudo-step increases diagonal dominance. A
                # forward pseudo-step can also point away from an unstable
                # root, so give unshifted Newton the last retry.
                failures += 1
                dt = dt/4 if failures < self.retries else 0.
                status = 'retry'
            else:
                status = 'stalled'

            if peak < self.tol:
                status = 'converged'
            elif iteration == self.maxiter and status != 'stalled':
                status = 'maxiter'

            step = NewtonStep(iteration, peak, rms, used_dt, alpha,
                              lin.iterations, lin.relres, lin.reason, status)
            # Do not keep work vectors alive across the next Krylov solve.
            del delta, lin
            report(step, q, r)
            if status not in {'accepted', 'retry'}:
                return step
