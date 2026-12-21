"""Reconstruct prior numerical screens before any new exact proposals."""

import numpy as np
from fractions import Fraction as F
import transfer_files as table
import cohort as c
import solver


def exercise(S, z, pct):
    g = (z - 50) / (z + 50)
    D = np.full(len(S), pct / 100)
    out = c.sb.outer(S, g, D)
    sel, b = c.sb.prepare(S, g, D, out)
    checks = {k: out[k] for k in ("bad", "low", "high", "unknown")}
    checks["near"] = ~(out["fit"] | out["bad"])
    union = np.zeros(len(S), bool)
    for fn in c.av.FUN:
        v = np.zeros(len(S), bool)
        if sel.any():
            v[sel] = c.sb.verify(b, fn(b))
        checks[fn.__name__] = v
        union |= v
    checks["pair"] = union
    checks["hard"] = out["unknown"] & ~union
    assert (
        sum(
            checks[k].astype(int)
            for k in ("low", "high", "bad", "pair", "hard", "near")
        )
        == 1
    ).all()
    return checks


def prior(S, ix, z, pct):
    if not len(ix):
        return {}
    c0, _ = c.ball.screen(S[ix], np.full(len(ix), pct / 100), (z - 50) / (z + 50))
    keys = ("reciprocity", "passive", "half", "final", "all_clear", "all_fail")
    return {int(q): {k: bool(c0[k][i]) for k in keys} for i, q in enumerate(ix)}


def make(root, guard):
    files, rows, S = table.read_all(root)
    assert len(S) == len(rows)
    groups = np.array([files[j]["group"] for j, i, d in rows])
    summary = []
    cases = {"hard": [], "controls": []}
    cache = {}
    for i, (z, pct) in enumerate(c.REGIMES):
        guard()
        masks = exercise(S, z, pct)
        ix = np.flatnonzero(masks["hard"])
        pri = prior(S, ix, z, pct)
        selection = [(int(q), None) for q in ix]
        for group in ("avx", "clay", "lab"):
            for name, expected in [
                ("low", "clear"),
                ("high", "short"),
                ("pair", "both"),
            ]:
                idx = map(int, np.flatnonzero((groups == group) & masks[name]))
                ix = sorted(
                    idx,
                    key=lambda q: c.sha(
                        f"portbounds.control.v2/{i}/{name}/{q}".encode()
                    ),
                )[:5]
                selection.extend((q, expected) for q in ix)
        for q, expected in selection:
            j, rno, data = rows[q]
            m = files[j]
            if q not in cache:
                cache[q] = table.canonical(m, data)
            h = F(z - 50, z + 50)
            rec = dict(S=cache[q], delta=str(F(pct, 100)), g=[str(h), 0], tau2="1/10")
            err = c.exact_deviation(rec, S[q])
            native = solver.record(S[q], F(pct, 100), h)
            adj = [k for k in (q - 1, q + 1) if 0 <= k < len(rows) and rows[k][0] == j]
            ext = [
                key
                for test, key in [("low", "clear"), ("high", "short")]
                if any(masks[test][k] for k in adj)
            ]
            row = dict(
                id=f"{j:03}-{rno}-Z{z}-D{pct}",
                index=q,
                file=j,
                positive_row=rno,
                member=m["member"],
                group=m["group"],
                family=m["family"],
                subgroup=m["subgroup"],
                load=z,
                radius=pct,
                expect=expected,
                input=rec,
                prior=pri.get(q),
                err=err,
                native=native,
                adjacent=ext,
            )
            cases["hard" if expected is None else "controls"].append(row)
        for m in files:
            if m["status"] != "used":
                continue
            base = m["start"]
            a = slice(base, base + m["sampled"])
            counts = {k: int(v[a].sum()) for k, v in masks.items()}
            summary.append(dict(file=m["file"], load=z, radius=pct, **counts))
    assert len(set(m["id"] for v in cases.values() for m in v)) == sum(
        map(len, cases.values())
    )
    assert sum(m["hard"] for m in summary) == len(cases["hard"])
    return cases, dict(
        files=files,
        census=summary,
        points=len(rows),
        scenarios=len(c.REGIMES),
        near=sum(m["near"] for m in summary),
        denominator=len(S) * len(c.REGIMES),
        max_conversion=max([m["err"] for v in cases.values() for m in v], default=0),
    )
