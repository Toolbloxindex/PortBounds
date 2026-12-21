"""Independent primal and dual bounds using only singular values.

This alternating direction method has no polar-factor or support-short test.
It sees no labels or ranks. Both candidate sides of the gap are feasible by
construction up to round-off. Convergence is checked from the actual gap.
"""

import numpy as np


def svals(x):
    return np.linalg.svd(x, compute_uv=False)


def trace_norm(x):
    return float(svals(x).sum())


def op(x):
    return float(svals(x)[0])


def pair(x, y):
    return float(np.vdot(x, y).real)


def prox(x, t):
    u, s, v = np.linalg.svd(x, full_matrices=False)
    if t < 0:
        q = (s.cumsum() - 1) / np.arange(1, len(s) + 1)
        j = np.flatnonzero(s > q)[-1]
        t = max(0.0, q[j])
    return (u * np.maximum(0, s - t)) @ v


def solve(A, T, tol=2.0e-9, limit=25000, init=None, guard=lambda: None):
    M = np.concatenate([A, T])
    m = len(A)
    scale = max(1.0, trace_norm(M))
    rho = max(1.0, (A.shape[1] + 1) / scale)
    z = M.copy()
    if init is not None:
        z[:m] -= init
    u = np.zeros_like(M)
    lo = -np.inf
    hi = np.inf
    for i in range(1, limit + 1):
        if i % 500 == 0:
            guard()
        b = prox(A - z[:m] - u[:m], -1.0)
        w = M - u
        w[:m] -= b
        z1 = prox(w, 1 / rho)
        u1 = z1 - w
        if i == 1 or i % 10 == 0 or i == limit:
            tmp = M.copy()
            bt = b / max(1.0, trace_norm(b))
            tmp[:m] -= bt
            upper = trace_norm(tmp)
            y = -rho * u1
            y /= max(1.0, op(y))
            lower = pair(y, M) - op(y[:m])
            if upper < hi:
                bestx = bt.copy()
                hi = upper
            if lower > lo:
                besty = y.copy()
                lo = lower
            if (hi - lo) / scale < tol:
                break
            if i % 50 == 0:
                prim = np.linalg.norm(u1 - u)
                dual = rho * np.linalg.norm(z1 - z)
                f = 2.0 if prim > 6 * dual else 0.5 if dual > 6 * prim else 1.0
                if 1.0e-4 < rho * f < 1.0e5:
                    rho *= f
                    u1 /= f
        z, u = z1, u1
    assert trace_norm(bestx) <= 1 + 1.0e-9 and op(besty) <= 1 + 1.0e-9
    return dict(
        b=bestx, w=besty, upper=hi, lower=lo, gap=(hi - lo) / scale, iterations=i
    )
