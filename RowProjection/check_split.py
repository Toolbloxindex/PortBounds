"""Fresh, reproducible challenge for the Gram split solver. No network."""

import os

for v in [
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ[v] = "1"
import sys, time, platform, argparse
from collections import Counter
import scipy, psutil
import numpy as np
from trial import random_unit, guard, save, read, sha, stamp, HERE, R
from split import Problem, herm, star
from independent import solve, trace_norm, op


def examples():
    gen = np.random.default_rng(202612210140)
    for n in (3, 5, 8):
        for cx in (False, True):
            for j in range(16):
                p = (1, 2, 3, n)[j % 4]
                r = max(1, n - [0, 1, 2, 0, 1][j % 5])
                m = r if j % 3 == 0 else n + 1
                k = p + 1
                tag = "general"
                if j == 15:
                    m = 768 if n > 3 else 256
                    tag = "tall"
                s = gen.uniform(0.11, 1.3, size=r)
                s *= gen.uniform(1.05, 3.8) / s.sum()
                a = random_unit(gen, m, r, cx) * s
                w = random_unit(gen, n, r, cx)
                A = a @ star(w)
                tau = gen.uniform(0.12, 1.0, size=p) * gen.uniform(0.25, 1.45)
                U = random_unit(gen, k, p, cx)
                if j in (5, 13) and r >= p and n > r:
                    V = w @ random_unit(gen, r, p, cx)
                    tag = "joint_null"
                else:
                    V = random_unit(gen, n, p, cx)
                T = (U * tau) @ star(V)
                label = f"{'C' if cx else 'R'}{n:02d}-{j:02d}"
                # Generate transforms for every case to make the stream explicit.
                P = random_unit(gen, n, n, cx)
                Q = random_unit(gen, k, k, cx)
                yield dict(name=label, A=A, T=T, n=n, p=p, r=r, tag=tag, P=P, Q=Q)


def control():
    from exact_split import main

    main()
    P = np.array([[1, 0.5], [0.5, 1.0]])
    L = P + np.diag([1.0, 0.0])
    A = np.diag([1.0, 0.6]) @ L
    T = np.vstack((np.array([[0, 0.8]]) @ L, 0.75 * P))
    out = []
    for j, (A, T) in enumerate(
        [
            (A, T),
            (np.diag([2.0, 0.8, 0.7]), np.diag([0.0, 0.6, 0.6])),
            (np.diag([1.0, 1.0, 0.5]), np.array([[0.25, 0.25, 0.25]])),
        ]
    ):
        p = Problem(A, T)
        test = p.solve()
        if j == 0:
            assert (
                abs(test["upper"] - 2.5) < 1.0e-7 and abs(test["alpha"] - 0.75) < 1.0e-7
            )
            assert (
                np.linalg.norm(test["X"] - np.array([[0.16, 0.32], [0.32, 0.64]]))
                < 1.0e-7
            )
        b = []
        for a in [0.05, 0.125, 0.25, 0.45, 0.6, 0.75, 1, 1.25, 2.0, 4.0, 8.0, 12.0]:
            z = p.weighted(a)
            h = z["budget"]
            assert h >= p.gamma - 1.0e-7 and abs(z["normalized_gap"]) < 1.0e-7
            b.append(dict(alpha=a, budget=h, gap=z["normalized_gap"]))
        assert np.min(np.diff([r["budget"] for r in b])) >= -1.0e-7
        if j == 1:
            assert all(abs(r["budget"] - 2.0) < 1.0e-7 for r in b[:6])
        out.append(dict(gamma=p.gamma, grid=b))
    return out


def evaluate(ex):
    A = ex["A"]
    T = ex["T"]
    P = ex["P"]
    Q = ex["Q"]
    start = time.process_time()
    p = Problem(A, T)
    x = p.solve()
    t1 = time.process_time()
    y = solve(A, T, guard=guard)
    t2 = time.process_time()
    z = Problem(A @ P, Q @ T @ P).solve()
    t3 = time.process_time()
    m = np.vstack([A, T])
    total = trace_norm(m)
    base = max(total - 1, np.hypot(trace_norm(A) - 1, trace_norm(T)))
    rank_ok = (
        p.n == np.linalg.matrix_rank(m)
        and p.p == ex["p"]
        and ex["r"] == np.linalg.matrix_rank(A)
    )
    feasible = all(trace_norm(a["B"]) <= 1 + 1.0e-9 for a in (x, z))
    X = x["X"]
    S = star(T) @ T
    feasible &= bool(
        min(np.linalg.eigvalsh(X).min(), np.linalg.eigvalsh(herm(S - X)).min())
        > -1.0e-8
    )
    gap = (
        max(x["upper"], y["upper"], z["upper"])
        - min(x["lower"], y["lower"], z["lower"])
    ) / total
    crossed = max(x["lower"], y["lower"], z["lower"], base) - min(
        x["upper"], y["upper"], z["upper"]
    )
    status = bool(
        rank_ok and feasible and -1.0e-10 <= gap < 0.00005 and crossed < 1.0e-8
    )
    out = {s: ex[s] for s in ("name", "n", "r", "p", "tag")}
    out.update(
        N=p.n,
        feasible=bool(feasible),
        support=bool(rank_ok),
        gap=gap,
        overlap_slack=-crossed,
        stack_triangle=base,
        commutator=float(np.linalg.norm(S @ X - X @ S)),
        admm=[y["lower"], y["upper"]],
        split=[x["lower"], x["upper"]],
        unitary=[z["lower"], z["upper"]],
        ok=status,
        method=x["method"],
        calls=x["calls"],
        gamma=p.gamma,
    )
    print(out["name"], out["method"], "gap", round(gap, 9), "ok", status, flush=True)
    return out, (t1 - start, t2 - t1, t3 - t2)


def run(check):
    st = stamp()
    start = time.monotonic()
    protocol = dict(
        seed=202612210140,
        sources={
            n: sha(HERE / n)
            for n in (
                "SPLIT.md",
                "SPLIT-PLAN.json",
                "exact_split.py",
                "rational.py",
                "check_split.py",
                "split.py",
                "trial.py",
                "independent.py",
            )
        },
    )
    receipt = R / "split-protocol.json"
    if check:
        assert read(receipt) == protocol
    else:
        save(receipt, protocol)
    extra = control()
    data = []
    times = []
    for d in examples():
        if (HERE / "PAUSE").exists():
            raise RuntimeError("timing pause")
        guard()
        z, t = evaluate(d)
        data.append(z)
        times.append(t)
    info = dict(
        count=len(data),
        success=sum(r["ok"] for r in data),
        categories=Counter(r["method"] for r in data),
        strict=sum(int(r["split"][0] - r["stack_triangle"] > 1.0e-6) for r in data),
        max_gap=max(r["gap"] for r in data),
        nullcases=sum(r["N"] < r["n"] for r in data),
        deficient=sum(r["r"] < r["n"] for r in data),
        full=sum(r["p"] == r["n"] for r in data),
    )
    out = dict(info=info, cases=data, grid=extra)
    report = R / "split.json"
    if check:
        expected = read(report)
        for a, b in zip(expected["cases"], data, strict=True):
            for k in ("name", "n", "p", "r", "ok"):
                assert a[k] == b[k]
            assert (
                max(a["split"][0], b["split"][0])
                <= min(a["split"][1], b["split"][1]) + 1.0e-8
            )
    else:
        save(report, out)
        p = psutil.Process().memory_info()
        stats = dict(
            started=st,
            ended=stamp(),
            cpu=time.process_time(),
            wall=time.monotonic() - start,
            peak=max(p.rss, getattr(p, "peak_wset", 0)),
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            colab=0,
            timings=np.sum(times, axis=0).tolist(),
        )
        if not (R / "split-cost.json").exists():
            save(R / "split-cost.json", stats)
        print(stats)
    print(info)
    print("exceptions", [r["name"] for r in data if not r["ok"]])
    if not all(r["ok"] for r in data):
        raise SystemExit(2)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    if not __debug__:
        raise SystemExit("enable assertions")
    run(cli.parse_args().check)
