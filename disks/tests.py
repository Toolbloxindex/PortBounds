"""Synthetic consistency, derivative, exact-control and tamper tests."""

import os

for v in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[v] = "1"

from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import time
from pathlib import Path

import numpy as np

import replay as ex
import second
import solver as op
import local


def boxed(a, b, c):
    return F(1), ex.Z(F(a, 2), F(b, 2)), -ex.LIMIT - F(c)


def circle_tests():
    s = ex.LIMIT
    p = F(1, 5)
    square = [boxed(i, j, p) for i, j in [(0, 1), (1, 0), (0, -1), (-1, 0)]]
    assert ex.excluded(square, s)
    for k in range(4):
        assert not ex.excluded(square[:k] + square[k + 1 :], s)
    tangent = [
        boxed(i, j, m)
        for i, j, m in [(0, 1, F(1, 10)), (1, 0, F(3, 10)), (0, -1, p / 2), (-1, 0, p)]
    ]
    assert not ex.excluded(tangent, s)
    line = [boxed(1, 0, 0), boxed(-1, 0, 0)]
    assert not ex.excluded(line, s)
    assert ex.excluded(line + square, s)
    empty = [boxed(1, 0, -p), boxed(-1, 0, -p)]
    assert ex.excluded(empty, s)
    assert ex.excluded([(F(0), ex.ZERO, F(1))], s)
    assert not ex.excluded([(F(1), ex.ZERO, -s)], s)
    assert not ex.excluded([], s)
    # Strictly outside all radii in the disk and equality at a rational corner.
    assert ex.excluded([boxed(-1, 0, -F(31, 100)), boxed(0, -1, -F(1, 10))], s)
    assert not ex.excluded([boxed(-1, 0, -F(3, 10)), boxed(0, -1, -F(1, 10))], s)


def make_public():
    base = json.loads((op.HERE.parent / "Reciprocal/certificates.json").read_bytes())
    for i, case in enumerate(base["cases"]):
        raw = case["rows"][-1]["row"]
        entries = [raw[k : k + 2] for k in (1, 5, 3, 7)]
        Z = case["load"]
        for tag, want, load, key in (
            ("lower", "short", Z, "lower"),
            ("upper", "both", Z, "upper"),
            ("matched", "clear", 50, "repeat_upper"),
            ("repeat", "both", Z, "repeat_lower"),
        ):
            g = F(load - 50, load + 50)
            rec = dict(S=entries, delta=case[key], g=[str(g), 0], tau2="1/10")
            yield f"through-{i + 1}-{tag}", rec, want
    hard = dict(
        S=[[a, 0] for a in [".3163", ".9986", ".9986", "-.313"]],
        delta=".05",
        g=[0, 0],
        tau2="1/10",
    )
    yield "synthetic-cross-weight", hard, "clear"
    yield "synthetic-matched", op.record([[0.316, 0.0], [0.0, 0.0]], ".01", 0), "both"
    yield (
        "synthetic-large",
        op.record([[0.75, 0.04j], [0.04j, 0.1]], ".02", F(-1, 3)),
        "short",
    )
    yield "synthetic-pole", op.record([[0, 0], [0, 1]], "1/2", F(4, 5)), "open"
    yield "synthetic-norm", op.record([[1.1, 0], [0, 0]], ".05", 0), "empty"
    yield "synthetic-skew", op.record([[0.1, 0.1j], [-0.1j, 0.1]], ".05", 0), "empty"
    yield (
        "synthetic-real-complex",
        op.record([[0.22, 0.075j], [0.075j, 0.12]], ".015", 0.15 + 0.43j),
        "clear",
    )


def cross_weight(hard):
    s = ex.Instance.from_record(hard)
    X = np.asarray([[0.3163, 0.9986], [0.9986, -0.313]]) * 20 / 21
    w = [20, 3, 0, 1, 380, 57, 0, 19]
    p = ex.package(hard, "clear", [op.pack(X)], [w])
    assert ex.check(hard, p) == "clear"
    assert second.audit(hard, p) > 0
    q = ex.quadratics(s)
    a, b, c = ex.disk(q, w)
    assert (
        b.i == 0
        and -b.r / a == F(60097, 200000)
        and (b.r / a) ** 2 - c / a == F(22649643, 96250000000)
    )
    assert not ex.excluded([ex.reciprocal_disk(s)], ex.LIMIT)
    return p


def corruptions(rows):
    by_name = {q["id"]: q for q in rows}
    defects = []

    def damaged(name, modify):
        r = deepcopy(by_name[name])
        modify(r)
        defects.append(r)

    h = "explicit-cross-weight"
    for method in [
        lambda r: r["proof"]["cuts"].clear(),
        lambda r: r["proof"]["cuts"].__setitem__(0, [0] * 8),
        lambda r: r["proof"]["cuts"].__setitem__(0, [1, 2, 0, 1, 0, 0, 0, 0]),
        lambda r: r["proof"]["cuts"].__setitem__(0, "reciprocal"),
        lambda r: r["proof"]["cuts"].__setitem__(0, [0, 0, 0, 0, 1, 0, 0, 0]),
        lambda r: r["proof"]["points"].clear(),
        lambda r: r["proof"]["points"][0].__setitem__(0, 2 * ex.UNIT),
        lambda r: r["proof"].__setitem__("label", "short"),
        lambda r: r["input"].__setitem__("delta", ".051"),
        lambda r: r["input"]["S"][0].__setitem__(0, ".3164"),
        lambda r: r["proof"].__setitem__("v", "v0"),
        lambda r: r["proof"].__setitem__("bind", "0" * 64),
        lambda r: r["proof"].__setitem__("forged", True),
    ]:
        damaged(h, method)
    for m in [
        lambda r: r["proof"]["points"].reverse(),
        lambda r: r["proof"]["points"].__setitem__(0, r["proof"]["points"][1]),
        lambda r: r["proof"]["points"][0].__setitem__(0, 0),
    ]:
        damaged("synthetic-matched", m)
    for row in defects:
        for f in (ex.check, second.audit):
            try:
                f(row["input"], row["proof"])
            except (ValueError, TypeError):
                continue
            raise RuntimeError(f"tamper admitted by {f.__name__} on {row['id']}")
    return len(defects)


def public_controls():
    rows = []
    for name, obj, want in make_public():
        p, stat = op.solve(obj)
        print(name, p["label"], stat, flush=True)
        assert p["label"] == want
        row = dict(id=name, input=obj, proof=p, expect=want)
        rows.append(row)
        if name == "synthetic-cross-weight":
            rows.append(
                dict(
                    id="explicit-cross-weight",
                    input=obj,
                    proof=cross_weight(obj),
                    expect=want,
                )
            )
    assert ex.audit_list(rows)["total"] == len(rows)
    print("Both checkers reject", corruptions(rows), "tamper cases each")
    return rows


def derivative_tests(seed=202612210204):
    rng = np.random.default_rng(seed)

    def gaussian():
        return rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))

    def error(a, b):
        return float(
            np.max(np.abs(a - b)) / max(1.0, np.max(np.abs(a)), np.max(np.abs(b)))
        )

    worst = np.zeros(4)
    for j in range(128):
        V = gaussian()
        X = V + V.T
        X *= rng.uniform(0.1, 0.98) / np.linalg.norm(X, 2)
        d = rng.uniform(0.012, 0.13)
        H = gaussian()
        S = X + rng.uniform(0.1, 0.87) * d * H / np.linalg.norm(H, 2)
        g = [0, F(1, 3), F(-1, 3), 0.12 + 0.6j][j % 4]
        rec = op.record(S, str(d), g)
        s = ex.Instance.from_record(rec)
        g = complex(g)
        Y = op.feedback(X, g)
        assert np.max(abs(X - op.original(Y, g))) < 1e-13
        assert abs(Y[0, 0] - op.response(X, g)) < 1e-13
        assert np.max(abs(Y - Y.T)) < 1e-13
        C = op.I + np.diag([0, g]) @ Y
        assert np.max(abs(Y - X @ C)) < 1e-13
        original = np.stack(
            [op.I - op.adj(X) @ X, d * d * op.I - op.adj(X - S) @ (X - S)]
        )
        translated = op.slacks(X, S, d, g)
        assert np.max(abs(translated - op.adj(C) @ original @ C)) < 1e-12
        B = op.Barrier(S, d, g, np.sqrt(0.1))
        v, U, grad, hess = B.state(Y, True)
        assert np.max(abs(translated @ U - op.I)) < 1e-10
        direction = rng.normal(size=6)
        direction /= np.linalg.norm(direction)
        step = 1e-6 * d
        p = B.state(Y + step * op.mat(direction), True)
        m = B.state(Y - step * op.mat(direction), True)
        D = local.Direct(s)
        a = np.zeros(6)
        n = direction * 1e-5
        errors = [
            error(-(p[0] - m[0]) / (2 * step), grad @ direction),
            error((p[2] - m[2]) / (2 * step), hess @ direction),
            error((D.loss(n)[0] - D.loss(-n)[0]) / (2.0e-5), D.loss(a)[1] @ direction),
            error(
                (D.constraints(n) - D.constraints(-n)) / (2.0e-5),
                D.gradient(a) @ direction,
            ),
        ]
        worst = np.maximum(worst, errors)
        # Compare the full exact homogeneous form with a direct calculation.
        W = op.weights(U)
        block = ex.weighted_block(ex.quadratics(s), W)
        M = (
            np.array([[complex(float(z.r), float(z.i)) for z in row] for row in block])
            / 1.0e14
        )
        w = np.array([Y[0, 0], Y[0, 1], Y[1, 1], 1])
        weights = []
        for a, b, c, f in (W[:4], W[4:]):
            weights.append([[a, complex(b, c)], [complex(b, -c), f]])
        direct = -np.trace(
            np.asarray(weights) / 1.0e14 @ translated, axis1=-2, axis2=-1
        ).sum()
        assert abs(w.conj() @ M @ w - direct) < 2.0e-14
        pred = ex.disk(ex.quadratics(s), W)
        a, b, c = pred
        s0 = Y[0, 0]
        lhs = (
            float(a) * abs(s0) ** 2
            + 2 * (float(b.r) * s0.real + float(b.i) * s0.imag)
            + float(c)
        )
        assert lhs / 1.0e14 < direct.real + 5.0e-13
    print("128 transformation, gradient, and curvature checks", worst)
    assert max(worst) < 5.0e-5


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    clock = time.process_time()
    circle_tests()
    derivative_tests()
    rows = public_controls()
    if sys.argv[1:] == ["--write-public"]:
        p = op.HERE / "receipts/examples.json"
        p.parent.mkdir(exist_ok=True)
        with p.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(rows, f, indent=2, sort_keys=True)
            f.write("\n")
    else:
        assert len(sys.argv) == 1
    print("PASS CPU", time.process_time() - clock)


if __name__ == "__main__":
    main()
