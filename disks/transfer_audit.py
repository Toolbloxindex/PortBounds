"""Check published counts offline. Supply --proofs after local regeneration."""

from fractions import Fraction as F
import time, sys, json
import replay as ex
import second

P = ex.HERE / "transfer"


def check(q, e):
    y = ex.check(q, e)
    second.audit(q, e)
    return y


def one(r, x):
    q = x["input"]
    p = x["proof"]
    assert (
        x["id"] == r["id"]
        and ex.digest(p) == r["proof"]
        and ex.digest(q) == r["input_sha256"]
    )
    assert F(q["delta"]) == F(r["radius"], 100) and F(q["g"][0]) == F(
        r["load"] - 50, r["load"] + 50
    )
    assert check(q, p) == r["label"]
    if r["valid"]:
        native = x["native"]
        assert check(native, dict(p, bind=ex.digest(native))) == r["label"]
        diff = ex.minus(ex.Instance.from_record(q).S, ex.Instance.from_record(native).S)
        eps = F(1, 10**11)
        assert sum(z.sq() for z in diff) <= eps**2
        d = F(q["delta"])
        lo = ex.Instance.from_record(dict(q, delta=str(d - eps)))
        for v in p["points"]:
            ex.witness(lo, v)
        if p["label"] != "both":
            wider = dict(q, delta=str(d + eps))
            assert check(wider, dict(p, bind=ex.digest(wider))) == p["label"]
    assert r["local"] == (x["local"] is not None)
    if x["local"] is not None:
        assert check(q, x["local"]) == "both"
    if "conic" in x:
        assert check(q, x["conic"]) == r["conic"]


def audit(data):
    files = data["design"]["files"]
    assert len(files) == 131
    census = data["design"]["census"]
    scans = [f for f in files if f["status"] == "used"]
    assert len({f["trace_id"] for f in scans}) == len(scans)
    assert {f["file"] for f in files} == set(range(131))
    assert (
        len(census)
        == 6 * len(scans)
        == len({(r["file"], r["load"], r["radius"]) for r in census})
    )
    cases = data["hard"]
    u = data["controls"]
    report = data["summary"]
    matrix = {}
    for c in census:
        f = files[c["file"]]
        assert c["load"] in (25, 50, 100) and c["radius"] in (1, 5)
        assert (
            c["bad"] + c["low"] + c["high"] + c["unknown"] + c["near"] == f["sampled"]
        )
        assert c["pair"] + c["hard"] == c["unknown"]
        matrix[(c["file"], c["load"], c["radius"])] = c["hard"]
    seen = set()
    for r in cases + u:
        m = files[r["file"]]
        assert (
            r["member"] == m["member"]
            and r["family"] == m["family"]
            and r["group"] == m["group"]
        )
        assert m["start"] <= r["index"] < m["start"] + m["sampled"]
        assert r["id"] not in seen
        seen.add(r["id"])
        if r["expect"] is None:
            matrix[(r["file"], r["load"], r["radius"])] -= 1
        assert r["valid"] == bool(
            r["label"] in ("clear", "short", "both") and r["native"] and r["roundoff"]
        )
        assert r["new_stable"] == bool(
            r["valid"]
            and r["label"] in ex.POINTS
            and r["expect"] is None
            and not r["prior"]["final"]
            and r["lip"] not in ex.POINTS
        )
    assert all(n == 0 for n in matrix.values())
    assert all(r["expect"] is None for r in cases) and all(
        r["expect"] is not None for r in u
    )
    assert (
        report["evaluated"]
        == sum(m["sampled"] for m in scans) * 6
        == data["design"]["denominator"]
    )

    def score(y, s):
        plus = [m for m in y if m["new_stable"]]
        assert len(y) == s["n"] and len({m["file"] for m in y}) == s["files"]
        assert sum(m["valid"] for m in y) == s["resolved"]
        assert sum(m["valid"] and m["label"] == "both" for m in y) == s[
            "decisions"
        ].get("both", 0)
        assert (
            len(plus) == s["additional"]
            and len({m["file"] for m in plus}) == s["additional_files"]
        )
        assert sum(r["label"] in r["adjacent"] for r in plus) == s["sampled_extensions"]
        assert sum(bool(r["error"]) for r in y) == s["errors"]
        assert sum(r["conflict"] for r in y) == s["conflicts"]

    score(cases, report["challenge"])
    score(u, report["controls"])
    for key in ("families", "collections", "laboratory"):
        f = {"families": "family", "collections": "group", "laboratory": "subgroup"}[
            key
        ]
        for tag, n in report[key].items():
            score([m for m in cases if m[f] == tag], n)
    if report["verdict"] == "GO":
        assert report["guard_pass"] and len(cases) >= 60 and len(u) >= 100
        assert all(r["valid"] and r["label"] == r["expect"] for r in u)
        assert all(not (r["conflict"] or r["error"]) for r in cases + u)
        assert len({r["file"] for r in cases}) >= 12
        assert len({r["family"] for r in cases}) >= 2
        assert sum(m["valid"] for m in cases) * 10 >= 9 * (
            len(cases) + sum(r["near"] for r in census)
        )
        plus = [r for r in cases if r["new_stable"]]
        assert (
            len(plus) >= 20
            and len({r["family"] for r in plus}) >= 2
            and len({r["file"] for r in plus}) >= 5
        )
        assert len(scans) * 100 >= 95 * sum(
            not f["status"].startswith("duplicate_") for f in files
        )
        other = [r for r in plus if r["group"] != "avx"]
        assert report["laboratory_extension"] == (
            len({r["group"] for r in other}) == 2
            and len({r["file"] for r in other}) >= 3
        )
    print(
        "Census verified",
        report["evaluated"],
        len(cases),
        len(u),
        report["verdict"],
        report["laboratory_extension"],
    )
    return cases + u


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    rows = audit(ex.load_json(P / "results.json"))
    if sys.argv[1:] == ["--proofs"]:
        with (ex.HERE / "cache/replication/proofs.jsonl").open(
            encoding="utf-8"
        ) as file:
            for r, line in zip(rows, file, strict=True):
                if time.process_time() > 292:
                    raise SystemExit("CPU stop")
                one(r, json.loads(line))
        print(
            "Proofs verified",
            len(rows),
            "process seconds",
            round(time.process_time(), 3),
        )
    elif len(sys.argv) > 1:
        raise SystemExit("use --proofs or no arguments")
