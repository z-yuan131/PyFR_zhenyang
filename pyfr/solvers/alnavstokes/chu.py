"""Dimensional ideal-gas Chu metric in (rho, velocity, pressure) coordinates.

R cancels in these coordinates. Use the same consistent pressure, density,
and velocity scaling as the direct pressure-variable equations.
"""

import numpy as np


def metric(base, gamma):
    base = np.asarray(base)
    rho, p = base[..., 0], base[..., -1]
    if gamma <= 1 or not np.isfinite(base).all() or (rho <= 0).any() or (p <= 0).any():
        raise ValueError('Chu metric requires gamma > 1 and positive rho/p')
    n = base.shape[-1]
    h = np.zeros((*base.shape[:-1], n, n))
    h[..., 0, 0] = gamma*p/((gamma - 1)*rho**2)
    h[..., 0, -1] = h[..., -1, 0] = -1/((gamma - 1)*rho)
    h[..., -1, -1] = 1/((gamma - 1)*p)
    for i in range(1, n - 1):
        h[..., i, i] = rho
    return h


def inverse_metric(base, gamma):
    h = metric(base, gamma)
    rho, p = np.asarray(base)[..., 0], np.asarray(base)[..., -1]
    h.fill(0)
    h[..., 0, 0] = rho**2/p
    h[..., 0, -1] = h[..., -1, 0] = rho
    h[..., -1, -1] = gamma*p
    for i in range(1, h.shape[-1] - 1):
        h[..., i, i] = 1/rho
    return h
