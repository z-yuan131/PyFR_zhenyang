"""Restarted, distributed GMRES for the matrix-free steady solve."""

from typing import NamedTuple

import numpy as np


class GMRESResult(NamedTuple):
    x: np.ndarray
    iterations: int
    relres: float
    converged: bool
    reason: str


def gmres(matvec, b, reduce_sum, *, restart, maxiter, rtol):
    """Solve Ax = b with a zero initial guess and real, rank-local vectors.

    matvec must leave its input intact. reduce_sum returns the global sum
    of a small 1D array on every rank. Each restart recomputes b - Ax. The
    returned residual is the Arnoldi least-squares estimate relative to
    ||b||, avoiding an extra operator evaluation on the last cycle.
    iterations counts Arnoldi steps, excluding restart residual evaluations.
    """
    if restart < 1 or maxiter < 1 or not 0 < rtol < 1:
        raise ValueError('Expected positive GMRES sizes and 0 < rtol < 1')
    b = np.asarray(b, dtype=float)
    if b.ndim != 1:
        raise ValueError('GMRES requires a flat vector')

    def norm(a):
        return np.sqrt(reduce_sum(np.array([a @ a]))[0])

    x = np.zeros_like(b)
    beta = bnorm = norm(b)
    if not np.isfinite(beta):
        return GMRESResult(x, 0, np.inf, False, 'nonfinite')
    if beta == 0:
        return GMRESResult(x, 0, 0., True, 'converged')

    # The next basis row doubles as the Arnoldi work vector.
    m = min(restart, maxiter)
    v = np.empty((m + 1, b.size))
    h = np.empty((m + 1, m))
    g = np.zeros(m + 1)
    np.divide(b, beta, out=v[0])
    it = 0

    while True:
        h.fill(0.)
        g[0] = beta
        for j in range(min(m, maxiter - it)):
            it += 1
            k = j + 1
            basis, w = v[:k], v[k]
            w[:] = matvec(v[j])

            # CGS2 batches all inner products into one reduction per pass.
            # All decisions depend on globally reduced quantities, including
            # detection of invalid entries on just one rank.
            for _ in range(2):
                dots = reduce_sum(basis @ w)
                if not np.isfinite(dots).all():
                    return GMRESResult(x, it, np.inf, False, 'nonfinite')
                h[:k, j] += dots
                w -= dots @ basis

            h[k, j] = length = norm(w)
            if not np.isfinite(length) or not np.isfinite(h[:k, j]).all():
                return GMRESResult(x, it, np.inf, False, 'nonfinite')

            # Solve only the small replicated problem. Explicitly form its
            # residual as lstsq returns an empty residual for deficient rank.
            hk, rhs = h[:k + 1, :k], g[:k + 1]
            y = np.linalg.lstsq(hk, rhs, rcond=None)[0]
            relres = np.linalg.norm(rhs - hk @ y)/bnorm
            if not np.isfinite(relres):
                return GMRESResult(x, it, np.inf, False, 'nonfinite')

            # An invariant space can give either a solution or a singular
            # problem. Never normalize a numerically vanishing direction.
            breakdown = length <= np.finfo(float).eps*abs(h[:k, j]).max()
            if relres <= rtol or breakdown or it == maxiter:
                break
            if k < m:
                w /= length

        x += y @ basis
        if relres <= rtol:
            return GMRESResult(x, it, relres, True, 'converged')
        if breakdown:
            return GMRESResult(x, it, relres, False, 'breakdown')
        if it == maxiter:
            return GMRESResult(x, it, relres, False, 'maxiter')

        np.subtract(b, matvec(x), out=v[0])
        beta = norm(v[0])
        if not np.isfinite(beta):
            return GMRESResult(x, it, np.inf, False, 'nonfinite')
        if beta <= rtol*bnorm:
            return GMRESResult(x, it, beta/bnorm, True, 'converged')
        v[0] /= beta
