"""Pin every previous AVX decision and recover the same positive-frequency rows.

The previous parser defines the inventory. Selected records are independently
converted from decimal dB/degree pairs to a portable decimal lattice. No raw
trace, privately derived input matrix or witness is included in the repository.
"""

import csv
from collections import Counter
import hashlib
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from fractions import Fraction as F
import io
import json
from pathlib import Path
import math
import zipfile

import numpy as np
import solver
import replay as ex
import avx_inventory
import score_return as sr
import score_avx as av
import search_ball as sb
import ball

BASE = solver.HERE.parent / "Reciprocal"
REGIMES = [(z, d) for z in (25, 50, 100) for d in (1, 5)]
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862")
LATTICE = D("1e-14")
BAND = F(1, 10**11)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def sources():
    with (BASE / "sources.csv").open("r", encoding="utf-8-sig", newline="") as stream:
        return {r["key"]: r for r in csv.DictReader(stream)}


def verify(root):
    table = sources()
    for k in range(5):
        fn = "avx%d.zip" % k
        p = root / fn
        record = table[fn]
        if (
            p.stat().st_size != int(record["size"])
            or sha(p.read_bytes()) != record["sha256"]
        ):
            raise ValueError(f"source mismatch {fn}")


def ri(db, degrees):
    # Deterministic 64-digit calculation followed by half-even rounding to
    # 14 places. It defines a numerical input, not a proof of device accuracy.
    with localcontext() as c:
        c.prec = 64
        c.rounding = ROUND_HALF_EVEN
        theta = D(degrees) % D(360)
        if theta > 180:
            theta -= D(360)
        if theta < -180:
            theta += D(360)
        y = theta * PI / D(180)
        c0, r = D(1), y
        cos, sin = c0, r
        for j in range(1, 49):
            c0 *= -(y * y) / D(2 * j * (2 * j - 1))
            r *= -(y * y) / D(2 * j * (2 * j + 1))
            cos += c0
            sin += r
        a = D(10) ** (D(db) / 20)
        return [format((a * v).quantize(LATTICE), "f") for v in (cos, sin)]


def canonical(row):
    return [ri(row[k], row[k + 1]) for k in (1, 5, 3, 7)]


def exact_deviation(record, S):
    r = ex.Instance.from_record(record)
    u = ex.Instance.from_record(solver.record(S, r.delta, F(0)))
    norm2 = sum(q.sq() for q in ex.minus(r.S, u.S))
    if norm2 > BAND**2:
        raise ArithmeticError("independent conversion differs by more than allowed")
    return math.sqrt(float(norm2))


def dbrows(raw):
    out = []
    for line in raw.decode("latin1").splitlines():
        u = line.split("!")[0].strip()
        if u and u[0] in '"-.+0123456789':
            parts = u.split()
            assert len(parts) == 9
            val = D(parts[0].strip('"').replace(",", ""))
            if val > 0:
                out.append(parts)
    return out


def read_files(root):
    verify(root)
    avx_inventory.cache = root
    fam, name, f, S, _ = av.batches("avx")
    assert len(S) == 16597 and len(set(name)) == 49
    idx = {}
    members = []
    for k in range(5):
        z, total, names = avx_inventory.chosen(k)
        with z:
            for n in names:
                raw = z.read(n)
                f0, S0, info = sr.read(raw)
                assert info["mode"] == "db"
                rows = dbrows(raw)
                assert len(rows) == len(S0)
                used = np.arange(len(rows))
                if len(rows) > 401:
                    used = np.linspace(0, len(rows) - 1, 401).astype(int)
                these = np.flatnonzero((fam == str(k)) & (name == n))
                assert len(used) == len(these) and np.array_equal(f0[used], f[these])
                assert np.array_equal(S0[used], S[these])
                key = sha(raw)
                members.append(dict(family=k, member_sha256=key, rows=len(these)))
                for a, i in zip(these, used, strict=True):
                    idx[int(a)] = (str(k), key, int(i), rows[int(i)])
    assert len(idx) == len(S) and len({m["member_sha256"] for m in members}) == 49
    return S, idx, members


def verified_masks(S, load, pct, i):
    g = (load - 50) / (load + 50)
    D = np.full(len(S), pct / 100)
    out = sb.outer(S, g, D)
    sel, b = sb.prepare(S, g, D, out)
    with np.load(BASE / "receipts" / f"avx_labels_{i}.npz", allow_pickle=False) as data:
        names = (
            "low",
            "high",
            "incompatible",
            "open",
            "remain",
            "union",
            "ordinary",
            "projected",
            "longsearch",
            "propose",
        )
        old = {k: data[k] for k in names}
    for v in old.values():
        assert v.dtype == np.bool_ and v.shape == (len(S),)
    for k, h in [
        ("low", "low"),
        ("high", "high"),
        ("incompatible", "bad"),
        ("open", "unknown"),
    ]:
        assert np.array_equal(old[k], out[h]), k
    union = np.zeros(len(S), bool)
    for fn in av.FUN:
        v = np.zeros(len(S), bool)
        v[sel] = sb.verify(b, fn(b))
        assert np.array_equal(old[fn.__name__], v), fn.__name__
        union |= v
    assert np.array_equal(union, old["union"])
    assert np.array_equal(old["open"] & ~union, old["remain"])
    assert not np.any(~(old["low"] | old["high"] | old["incompatible"] | old["open"]))
    return old


def make(root, guard=lambda: None):
    S, idx, members = read_files(root)
    selections = {"rows": [], "controls": []}
    all_counts = []
    cache = {}
    for i, (z, pct) in enumerate(REGIMES):
        guard()
        masks = verified_masks(S, z, pct, i)
        all_counts.append({k: int(sum(v)) for k, v in masks.items()})
        unresolved = np.flatnonzero(masks["remain"])
        assert len(unresolved) == (9, 26, 3, 12, 44, 119)[i]
        c, _ = ball.screen(
            S[unresolved], np.full(len(unresolved), pct / 100), (z - 50) / (z + 50)
        )
        additional = {
            int(q): {
                k: bool(c[k][j])
                for k in (
                    "reciprocity",
                    "passive",
                    "half",
                    "final",
                    "all_clear",
                    "all_fail",
                )
            }
            for j, q in enumerate(unresolved)
        }
        for mask, n, label in [
            ("remain", None, None),
            ("union", 20, "both"),
            ("low", 12, "clear"),
            ("high", 12, "short"),
        ]:
            use = list(map(int, np.flatnonzero(masks[mask])))
            if n is not None:
                use = sorted(
                    use,
                    key=lambda q: sha(f"portbounds.control.v1/{i}/{mask}/{q}".encode()),
                )[:n]
                assert len(use) == n
            for q in use:
                family, h, j, row = idx[q]
                if q not in cache:
                    cache[q] = canonical(row)
                rec = dict(
                    S=cache[q],
                    delta=str(F(pct, 100)),
                    g=[str(F(z - 50, z + 50)), 0],
                    tau2="1/10",
                )
                err = exact_deviation(rec, S[q])
                slug = f"{family}-{h[:16]}-{j}-Z{z}-D{pct}"
                dest = "rows" if n is None else "controls"
                selections[dest].append(
                    dict(
                        id=slug,
                        index=q,
                        positive_row=j,
                        member=h,
                        family=family,
                        load=z,
                        radius=pct,
                        expect=label,
                        input=rec,
                        prior=additional.get(q),
                        err=err,
                        native=solver.record(S[q], F(pct, 100), F(z - 50, z + 50)),
                    )
                )
    assert len(selections["rows"]) == 213 and len(selections["controls"]) == 264
    ids = selections["rows"] + selections["controls"]
    assert len({r["id"] for r in ids}) == len(ids)
    assert (
        sum(a["union"] for a in all_counts) == 8190
        and sum(a["open"] for a in all_counts) == 8403
    )
    return selections, dict(
        cases=all_counts,
        members=members,
        primary_files=len({p["member"] for p in selections["rows"]}),
        counts=dict(Counter(p["family"] for p in selections["rows"])),
        max_conversion_error=max(r["err"] for r in ids),
        norm_limit=str(BAND),
    )
