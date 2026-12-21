"""Locked generic and adversarial sweep for the fixed-row criterion."""

import os

for name in [
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ[name] = "1"
import argparse, datetime, hashlib, json, time, sys, platform
from pathlib import Path
import numpy as np
import psutil
from independent import solve, op, trace_norm, pair
from classify import identify, adj, herm, rk

HERE = Path(__file__).resolve().parent
R = HERE / "results"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def raw(d):
    return (json.dumps(d, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def save(p, d):
    p.parent.mkdir(parents=True, exist_ok=True)
    b = raw(d)
    if p.exists():
        if p.read_bytes() != b:
            raise ValueError("record changed " + str(p))
    else:
        p.write_bytes(b)


def read(p):
    return json.loads(p.read_bytes())


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(
        timespec="milliseconds"
    )


def guard():
    mem = psutil.Process().memory_info()
    if (
        time.process_time() > 1100
        or max(mem.rss, getattr(mem, "peak_wset", 0)) >= 2**30
    ):
        raise RuntimeError("budget")
    if (HERE / "PAUSE").exists():
        raise RuntimeError("shared host pause")


def random_unit(rng, m, n, c):
    x = rng.standard_normal((m, n))
    if c:
        x = x + 1j * rng.standard_normal((m, n))
    return np.linalg.qr(x, mode="reduced")[0]


def inputs():
    rng = np.random.default_rng(202612210117)
    for n in (3, 4, 5, 8):
        for complex_data in (False, True):
            for j in range(16):
                p = (1, n - 1, n, max(1, n // 2))[j % 4]
                r = n if j % 5 not in (2, 4) else max(1, n - 1 - j % 3)
                m = r if j % 5 == 2 else n + 1
                sig = np.sort(rng.uniform(0.22, 1.7, r))[::-1].copy()
                sig *= (1.08, 1.78, 3.8, 7.3)[j // 4] / sig.sum()
                A = (random_unit(rng, m, r, complex_data) * sig) @ adj(
                    random_unit(rng, n, r, complex_data)
                )
                tau = rng.uniform(0.35, 1.5, p) * (0.18 if j % 2 else 0.65)
                T = (random_unit(rng, n + 1, p, complex_data) * tau) @ adj(
                    random_unit(rng, n, p, complex_data)
                )
                yield f"{'C' if complex_data else 'R'}{n:02d}-{j:02d}", A, T, p, r
    # Correlated lower directions reveal the difference between ambient n and support N.
    for n in (3, 4, 6):
        for r in (1, 2, n - 1):
            for p in (1, r):
                L = random_unit(rng, n + 1, r, True)
                V = adj(random_unit(rng, n, r, True))
                A = (L * (rng.uniform(0.8, 2, r) + 0.5)) @ V
                T = random_unit(rng, n, p, True) @ (0.27 * V[:p])
                yield f"shared-{n}-{r}-{p}", A, T, p, r
    for n in (2, 3, 7):
        for p in (1, n):
            A = np.eye(n) * 0.77 / n
            T = 0.8 * np.eye(n)[:p]
            yield f"interior-{n}-{p}", A, T, p, n
        for p in (n - 1, n):
            A = np.eye(n)
            T = 0.5 * np.eye(n)[:p]
            yield f"equality-{n}-{p}", A, T, p, n


def gamma_other(A, T):
    # Work in the row-space basis of [A;T] from a separate Hermitian eigensolve.
    # H Z (Z* H Z)^(-1) Z* H equals the short onto H ker(T).
    M = np.concatenate([A, T])
    m = len(A)
    w, V = np.linalg.eigh(herm(adj(M) @ M))
    use = w > 1.0e-11 * max(1.0, w[-1])
    Z = V[:, use]
    low = T @ Z
    evals, Q = np.linalg.eigh(herm(adj(low) @ low))
    K = Q[:, evals < 1.0e-11 * max(1.0, evals[-1])]
    if not K.shape[1]:
        return 0.0
    h = np.sqrt(w[use])
    return float(
        np.trace(
            np.linalg.solve(adj(K) @ (h[:, None] * K), adj(A @ Z @ K) @ (A @ Z @ K))
        ).real
    )


def check_one(name, A, T, p, r):
    guard()
    z = identify(A, T)
    m = np.concatenate((A, T))
    scale = max(1.0, trace_norm(m))
    assert z["p"] == p and rk(A) == r
    g = z["gamma"]
    other = None
    if g is not None:
        other = gamma_other(A, T)
        assert abs(g - other) < 1.0e-7
        if r == A.shape[1]:
            s = np.linalg.svd(A, compute_uv=False)
            cap = z["q"]
            assert s[len(s) - cap :].sum() - 1.0e-7 <= g <= s[:cap].sum() + 1.0e-7
    check = solve(A, T, guard=guard)
    b = check["b"]
    w = check["w"]
    ub = trace_norm(np.vstack((A - b, T)))
    lb = pair(w, m) - op(w[: len(A)])
    error = (ub - lb) / scale
    assert -1.0e-11 <= error < 0.00005, (name, error, check["iterations"])
    tri = z["triangle"]
    stack = float(np.hypot(max(0, z["top"] - 1), trace_norm(T)))
    assert ub >= max(tri, stack) - 1.0e-9
    if z["category"] in ("single", "threshold", "face"):
        assert ub - tri <= scale * (error + 1.0e-8)
    if z["category"] == "strict":
        assert ub >= tri - 1.0e-9
    cost = []
    for candidate in z["witness"]:
        obj = trace_norm(np.concatenate((A - candidate, T)))
        assert trace_norm(candidate) <= 1 + 1.0e-9
        assert lb - 1.0e-9 <= obj <= ub + 1.0e-9
        cost.append(obj)
    width = 0.0
    if len(cost) > 1:
        width = trace_norm(z["witness"][1] - z["witness"][2])
        assert width > 1.0e-10
    return dict(
        name=name,
        n=A.shape[1],
        p=p,
        r=r,
        N=z["N"],
        gamma=g,
        gamma_other=other,
        category=z["category"],
        gap=error,
        lower=lb,
        upper=ub,
        stack=stack,
        triangle=tri,
        attained=cost,
        width=width,
        iterations=check["iterations"],
        both_strict=bool(lb > max(stack, tri) + 1.0e-7 * scale),
    )


def compute():
    from collections import Counter

    rows = []
    for j, args in enumerate(inputs()):
        row = check_one(*args)
        row["case"] = j
        rows.append(row)
        if j % 20 == 0:
            print(j, args[0], round(time.process_time(), 2), flush=True)
    groups = Counter(r["category"] for r in rows)
    stats = dict(
        groups=groups,
        max_gap=max(r["gap"] for r in rows),
        max_short_discrepancy=max(
            abs(r["gamma"] - r["gamma_other"]) for r in rows if r["gamma"] != None
        ),
        both_strict=sum(r["both_strict"] for r in rows),
        generic=sum(r["name"][0] in "RC" for r in rows),
        tested=len(rows),
    )
    return dict(stats=stats, cases=rows)


def validate(z, expected):
    a = expected["cases"]
    b = z["cases"]
    assert len(a) == len(b) >= 50
    for x, y in zip(a, b, strict=True):
        for k in ("n", "r", "p", "N", "name", "category", "case"):
            assert x[k] == y[k]
        if x["gamma"] is not None:
            assert abs(x["gamma"] - y["gamma"]) < 1.0e-7
        assert max(x["lower"], y["lower"]) <= min(x["upper"], y["upper"]) + 1.0e-8


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    a = cli.parse_args()
    start = time.monotonic()
    now = stamp()
    proto = dict(
        files={
            f: sha(HERE / f)
            for f in (
                "independent.py",
                "trial.py",
                "classify.py",
                "THEOREMS.md",
                "PLAN.json",
            )
        }
    )
    q = R / "protocol.json"
    result = R / "sweep.json"
    if a.check:
        assert read(q) == proto
    else:
        save(q, proto)
    z = compute()
    print(z["stats"])
    if a.check:
        validate(z, read(result))
    else:
        save(result, z)
        p = psutil.Process().memory_info()
        usage = dict(
            started=now,
            ended=stamp(),
            cpu=time.process_time(),
            wall=time.monotonic() - start,
            peak=max(p.rss, getattr(p, "peak_wset", 0)),
            python=platform.python_version(),
            numpy=np.__version__,
            colab=0,
        )
        if not (R / "cost.json").exists():
            save(R / "cost.json", usage)
        print(usage)
