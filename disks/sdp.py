"""Independent general-purpose SDP search in shifted feedback coordinates.

Uses the triangular PSD convention documented at
https://clarabel.org/stable/examples/example_sdp/
No certificate depends on the solver status or tolerance.
"""

import os

for v in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[v] = "1"

from collections import Counter
import math
import time
import sys
import argparse
from pathlib import Path
import numpy as np
from scipy import sparse
import clarabel as cl

import replay as ex
import second
import solver as op


# Column-major upper triangle, oblique entries scaled for the trace pairing.
J, K = np.tril_indices(8)
FACTORS = np.where(J == K, 1.0, np.sqrt(2.0))


def pack(A):
    B = np.block([[A.real, -A.imag], [A.imag, A.real]])
    return B[K, J] * FACTORS


def unpack(v):
    B = np.zeros((8, 8))
    B[K, J] = np.asarray(v) / FACTORS
    B[J, K] = B[K, J]
    return (B[:4, :4] + B[4:, 4:]) + 1j * (B[4:, :4] - B[:4, 4:])


def coefficient_maps(S, d, g, Y0):
    # Q and R are for the unshifted constraints. Build the actual value at
    # Y0 from the wave residual to avoid cancellation in the small error ball.
    G = np.diag([0, g])
    N = op.I - S @ G
    Q = [op.I - op.adj(G) @ G, op.adj(N) @ N - d * d * op.adj(G) @ G]
    R = [-op.adj(G), -op.adj(N) @ S - d * d * op.adj(G)]
    A = op.I + G @ Y0
    M = Y0 - S @ A
    L = [op.adj(A) @ A - op.adj(Y0) @ Y0, d * d * (op.adj(A) @ A) - op.adj(M) @ M]
    blocks = []
    offset = []
    scales = [max(d, 1e-5), d * d]
    for j, k in enumerate(scales):
        T = Q[j] @ Y0 + R[j]
        D = op.adj(np.linalg.cholesky(Q[j]))
        X = np.zeros((4, 4), complex)
        X[:2, :2] = L[j] / k
        X[2:, 2:] = op.I
        offset.append(pack(X))
        deriv = []
        for E in op.E:
            X = np.zeros((4, 4), complex)
            X[:2, :2] = -d * (op.adj(E) @ T + op.adj(T) @ E) / k
            X[2:, :2] = d * D @ E / math.sqrt(k)
            X[:2, 2:] = op.adj(X[2:, :2])
            deriv.append(-pack(X))
        blocks.append(np.stack(deriv, axis=1))
    return sparse.csc_matrix(np.vstack(blocks)), np.concatenate(offset), scales


def query(system, Y0, d, tau, phase):
    A, b, scales = system
    c = np.zeros(6)
    H = np.zeros(6)
    if phase is None:
        c[:2] = (Y0[0, 0].real / tau, Y0[0, 0].imag / tau)
        H[:2] = d / tau
    else:
        c[:2] = (-phase.real, -phase.imag)
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.max_iter = 200
    settings.tol_gap_abs = 1.0e-10
    settings.tol_gap_rel = 1.0e-10
    settings.tol_feas = 1.0e-10
    settings.chordal_decomposition_enable = False
    cones = [cl.PSDTriangleConeT(8) for _ in range(2)]
    sol = cl.DefaultSolver(
        sparse.diags(H, format="csc"), c, A, b, cones, settings
    ).solve()
    v = np.asarray(sol.z)
    W = np.stack(
        [unpack(v[36 * k : 36 * k + 36])[:2, :2] / q for k, q in enumerate(scales)]
    )
    return Y0 + d * op.mat(np.asarray(sol.x)), W, str(sol.status), int(sol.iterations)


def solve(rec, max_queries=7):
    points = {}
    Q = ex.Instance.from_record(rec)
    S, d, g, tau = op.arr(Q)
    X, err, _ = op.rp.nearest(S)
    gap = d - float(err)
    qrp = ex.quadratics(Q)
    disks = []
    cuts = []
    effort = []

    def finish(label, pts, cs):
        p = ex.package(rec, label, pts, cs)
        ex.check(rec, p)
        if Q.tau2 == ex.LIMIT:
            second.audit(rec, p)
        return p, effort

    def add(X):
        v = op.pack(X)
        try:
            side = ex.witness(Q, v)
        except ex.Invalid:
            return False
        if side not in points:
            points[side] = v
        return True

    if gap <= 1.0e-13:
        return finish("open", [], [])
    X0 = X * (1 - min(0.15, gap * 0.38))
    Y0 = op.feedback(X0, g)
    if not add(X0):
        return finish("open", [], [])
    side = next(iter(points))
    d0 = ex.reciprocal_disk(Q)
    if ex.excluded([d0], Q.tau2):
        return finish(side, [points[side]], ["reciprocal"])
    disks.append(d0)
    cuts.append("reciprocal")
    system = coefficient_maps(S, d, g, Y0)
    center = complex(-float(d0[1].r), -float(d0[1].i))
    tried = []
    for j in range(max_queries):
        if side == "short":
            phase = None
        elif j == 0:
            phase = center / abs(center) if abs(center) > 0 else complex(1.0)
        else:
            phase = op.next_phase(disks, tau, tried)
            if phase is None:
                break
        if phase is not None:
            tried.append(phase)
        Y, W, status, n = query(system, Y0, d, tau, phase)
        effort.append([status, n])
        if np.isfinite(Y).all() and abs(1 + g * Y[1, 1]) > 1.0e-12:
            Z = op.original(Y, g)
            for k in (0.0, 1.0e-10, 1.0e-8, 1.0e-6, 1.0e-4, 0.001, 0.01, 0.1):
                if add((1 - k) * Z + k * X0):
                    break
            if len(points) == 2:
                return finish("both", [points[k] for k in ex.POINTS], [])
        if np.isfinite(W).all() and np.trace(W, axis1=-2, axis2=-1).real.sum() > 0:
            p = op.weights(W)
            h = ex.disk(qrp, p)
            if ex.excluded([h], Q.tau2):
                return finish(side, [points[side]], [p])
            disks.append(h)
            cuts.append(p)
            if ex.excluded(disks, Q.tau2):
                return finish(side, [points[side]], cuts)
        if phase is None:
            break
    return finish("open", [], [])


def validate():
    import tests

    rng = np.random.default_rng(5760)
    for k in range(40):
        A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        H = A + op.adj(A)
        Z = rng.normal(size=36)
        assert abs(pack(H) @ Z - np.trace(H @ unpack(Z)).real) < 1.0e-10
        assert np.max(abs(unpack(pack(H)) - 2 * H)) < 1.0e-12
        # Test the affine PSD lift against the nonlinear inequalities at
        # arbitrary feasible and infeasible points, not just at solutions.
        X = op.mat(rng.normal(size=6) * 0.16)
        S = X + (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) * 0.03
        d = 0.05
        g = 0.15 - 0.32j
        Y0 = op.feedback(X, g)
        A, b, scale = coefficient_maps(S, d, g, Y0)
        t = rng.normal(size=6)
        M = b - A @ t
        Y = Y0 + d * op.mat(t)
        L = op.slacks(op.original(Y, g), S, d, g)
        for j in range(2):
            B = unpack(M[j * 36 : (j + 1) * 36]) / 2
            V = B[:2, :2] - B[:2, 2:] @ B[2:, :2]
            assert np.max(abs(scale[j] * V - L[j])) < 1.0e-11
    for name, obj, want in tests.make_public():
        if want in ("empty", "open"):
            continue
        p, w = solve(obj)
        print("control", name, want, p["label"], w, flush=True)
        assert p["label"] in ("open", want)


def compare(check):
    cases = ex.load_json(op.HERE / "cache/pilot_proofs.json")["rows"]
    assert len(cases) == 213
    rows = []
    private = []
    stamp = (time.process_time(), time.monotonic())
    for i, case in enumerate(cases):
        if (op.HERE.parent / "PAUSE").exists() or time.process_time() - stamp[0] > 300:
            raise RuntimeError("resource stop")
        p, work = solve(case["input"])
        original = case["proof"]["label"]
        if p["label"] != original and "open" not in (p["label"], original):
            raise RuntimeError("contradictory proofs")
        rows.append(dict(id=case["id"], label=p["label"], prior=original, effort=work))
        private.append(dict(id=case["id"], input=case["input"], proof=p))
    out = dict(
        version=cl.__version__,
        cpu=time.process_time() - stamp[0],
        wall=time.monotonic() - stamp[1],
        counts=dict(Counter(r["label"] for r in rows)),
        statuses=dict(Counter(w[0] for r in rows for w in r["effort"])),
        diffs=[r["id"] for r in rows if r["label"] != r["prior"]],
        rows=rows,
    )
    print({k: v for k, v in out.items() if k != "rows"})
    from pilot import store

    target = op.HERE / "receipts/sdp.json"
    if check:
        previous = ex.load_json(target)
        assert all(
            (u["id"], u["label"]) == (v["id"], v["label"])
            for u, v in zip(rows, previous["rows"], strict=True)
        )
    else:
        store(target, out)
    store(op.HERE / "cache/sdp_proofs.json", private, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--compare", action="store_true")
    args = cli.parse_args()
    validate()
    if args.check or args.compare:
        compare(args.check)
