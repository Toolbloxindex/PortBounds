"""A shorted-operator test for projections in the nuclear norm.

Ranks and equality to the radius need independent care near singularities.
The numerical guard uses a conventional relative rank cutoff. It cannot
certify exact rank in a measurement. See exact.py for rational examples.
"""

import numpy as np


def adj(x):
    return x.conj().T


def herm(x):
    return (x + adj(x)) * 0.5


def norm(x):
    return float(np.linalg.svd(x, compute_uv=False).sum())


def tol(s):
    return 3.0e-12 * max(1.0, float(s[0])) if len(s) else 3.0e-12


def rk(x):
    s = np.linalg.svd(x, compute_uv=False)
    return int(np.count_nonzero(s > tol(s)))


def identify(a, t, epsilon=1.0e-9):
    A, T = map(np.asarray, (a, t))
    if (
        A.ndim != 2
        or T.ndim != 2
        or A.shape[1] != T.shape[1]
        or not min(A.shape + T.shape)
    ):
        raise ValueError("incompatible blocks")
    if not np.all(np.isfinite(A)) or not np.all(np.isfinite(T)):
        raise ValueError("nonfinite")
    M = np.concatenate((A, T))
    u, s, v = np.linalg.svd(M, full_matrices=False)
    active = s > tol(s)
    N = int(active.sum())
    p = rk(T)
    q = N - p
    if q < 0:
        raise ValueError("ambiguous scaling")
    lo = float(s.sum()) - 1
    record = dict(N=N, p=p, q=q, triangle=lo, top=norm(A))
    if record["top"] <= 1.0:
        return dict(
            **record, category="inside", gamma=None, witness=[A.copy()], unique=True
        )
    # Right coordinates are the retained singular vectors of M. H is diagonal.
    H = s[active]
    U = u[: len(A), active]
    V = u[len(A) :, active]
    Vh = v[active]
    Z = np.linalg.svd(V, full_matrices=True)[2][p:].conj().T
    G = herm(np.linalg.inv(herm(adj(Z) @ (Z / H[:, None])))) if q else np.zeros((0, 0))
    gamma = float(np.trace(G).real)
    if not np.isfinite(gamma):
        raise ArithmeticError("scale")
    if abs(gamma - 1.0) <= epsilon:
        # A floating equality is not an exact decision on repeatability of a face.
        return dict(
            **record,
            category="threshold",
            gamma=gamma,
            witness=[],
            unique=True if q < 2 else None,
        )
    if gamma < 1:
        return dict(**record, category="strict", gamma=gamma, witness=[], unique=True)
    blocks = [G / gamma]
    if q >= 2:
        e, L = np.linalg.eigh(G)
        # Shift mass between the two largest eigenvalues. The perturbation is
        # at most half the smallest slack in the two scalar inequalities.
        delta = min(1.0, gamma - 1.0) * float(e[-2]) / (2 * gamma)
        P = delta * (L[:, [-1]] @ adj(L[:, [-1]]) - L[:, [-2]] @ adj(L[:, [-2]]))
        blocks.extend((blocks[0] - P, blocks[0] + P))
    examples = [(U @ Z) @ b @ (adj(Z) @ Vh) for b in blocks]
    return dict(
        **record,
        category="face" if q >= 2 else "single",
        gamma=gamma,
        witness=examples,
        unique=q < 2,
    )
