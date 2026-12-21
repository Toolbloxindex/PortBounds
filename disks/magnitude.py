"""Descriptive audit of two excluded magnitude/angle files. No primary credit."""

from pathlib import Path
from collections import Counter
import argparse, time
from fractions import Fraction as F
import transfer as tr
import transfer_audit as audit
import transfer_screen as screen
import transfer_files as table
import cohort as c
import numpy as np
import replay as ex
import solver
import touchstone as ts


def supplement(root):
    d = ex.load_json(tr.P / "results.json")
    rows = d["design"]["files"]
    failed = [x for x in rows if x["status"] == "unsupported"]
    assert [x["file"] for x in failed] == [28, 53]
    fresh, used = table.extract(root)
    used.update(m["trace_id"] for m in rows if m["status"] == "used")
    results = []
    for src in failed:
        j = src["file"]
        raw = fresh[j][-1]
        assert c.sha(raw) == src["member"]
        f, S, mode = c.sr.read(raw)
        assert not mode["flags"]
        h = table.trace(f, S)
        assert h == src["trace_id"]
        if h in used:
            results.append(dict(file=j, status="duplicate"))
            continue
        used.add(h)
        kind, grid = ts.parse(raw)
        assert kind == mode["mode"] == "ma"
        grid = [u for u in grid if u[0] > 0]
        assert len(grid) == len(f) and all(
            abs(float(a[0]) - v) <= 1e-12 * max(1, v)
            for a, v in zip(grid, f, strict=True)
        )
        ix = (
            np.arange(len(f))
            if len(f) <= 401
            else np.linspace(0, len(f) - 1, 401).astype(int)
        )
        data = S[ix]
        diagnostics = []
        for z, p in c.REGIMES:
            m = screen.exercise(data, z, p)
            prior = screen.prior(data, np.flatnonzero(m["hard"]), z, p)
            out = []
            for q in prior:
                r = int(ix[q])
                rec = dict(ts.context(grid[r], kind, z), delta=str(F(p, 100)))
                c.exact_deviation(rec, data[q])
                v = dict(
                    id=f"extra-{j}-{r}-{z}-{p}",
                    index=q,
                    file=j,
                    positive_row=r,
                    member=h,
                    group="avx",
                    family="avx1",
                    subgroup="avx1",
                    load=z,
                    radius=p,
                    expect=None,
                    input=rec,
                    prior=prior[q],
                    native=solver.record(data[q], F(p, 100), F(z - 50, z + 50)),
                    adjacent=[],
                )
                answer, proof = tr.evaluate(v, True, Counter())
                audit.one(answer, proof)
                out.append(answer)
            diagnostics.append(
                dict(
                    load=z,
                    radius=p,
                    counts={k: int(a.sum()) for k, a in m.items()},
                    challenges=out,
                )
            )
        results.append(dict(file=j, format=kind, sampled=len(ix), data=diagnostics))
    return dict(
        note="Separate exploratory check. No change to transfer results.", files=results
    )


if __name__ == "__main__":
    assert __debug__
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, default=table.HERE / "cache/inputs")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    tr.verify()
    lines = supplement(args.cache)
    h = tr.P / "magnitude.json"
    if args.record:
        tr.save(h, lines)
    else:
        assert lines == ex.load_json(h)
    for row in lines["files"]:
        total = Counter()
        for v in row.get("data", []):
            total.update(v["counts"])
        hard = [z for r in row.get("data", []) for z in r["challenges"]]
        print(row["file"], row.get("sampled"), dict(total), tr.counts(hard))
    print("supplement only", time.process_time())
