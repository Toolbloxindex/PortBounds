"""Build the standalone viewer from exact checked inputs and local sources."""

from pathlib import Path
from fractions import Fraction as F
import argparse
import hashlib
import json
import sys


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "disks"))
import replay as ex
import near
import second


def representative(case, entry):
    """Use a well-separated, admissible measured-example pair when possible."""
    radius = case["repeat_upper"]
    ctx = entry["context"]
    instance = dict(ctx, delta=radius)
    r = ex.Instance.from_record(instance)
    anchor = entry["first"]["point"]
    witnesses = []
    for name in ("illustration", "first"):
        src = case[name]
        assert src[1] == src[2]
        seq = [F(x) * ex.UNIT for j in (0, 1, 3) for x in src[j]]
        for k in (0, F(1, 10**11), F(1, 10**9), F(1, 10**6), F(1, 1000)):
            v = [round(a * (1 - k) + b * k) for a, b in zip(seq, anchor, strict=True)]
            try:
                ex.witness(r, v)
                witnesses.append(v)
                break
            except ex.Invalid:
                pass
    if len(witnesses) != 2:
        return None
    proof = ex.package(instance, "both", witnesses, [])
    ex.check(instance, proof)
    second.audit(instance, proof)
    return dict(radius=radius, proof=proof)


def data():
    source = ex.load_json(BASE / "Reciprocal/certificates.json")
    margins = ex.load_json(BASE / "disks/receipts/margins.json")
    test = ex.load_json(BASE / "disks/receipts/examples.json")
    cases = []
    for k, item in enumerate(source["cases"], 1):
        info = item["rows"][-1]
        raw = info["row"]
        targets = {}
        for load in (25, 50, 100):
            key = f"through-{k}-{load}"
            m = margins[key]
            a, b, l, h = near.bracket(m)
            assert m["context"] == dict(
                S=[raw[j : j + 2] for j in (1, 5, 3, 7)],
                g=[str(F(load - 50, load + 50)), 0],
                tau2="1/10",
            )
            assert a < b <= l < h and m["change"]["stable"] is not None
            assert h - l <= F(1, 10**6)
            library = []
            if load == item["load"]:
                example = representative(item, m)
                if example:
                    library.append(example)
            for x in test:
                if (
                    x["input"]["S"] != m["context"]["S"]
                    or x["input"]["g"] != m["context"]["g"]
                ):
                    continue
                if x["proof"]["label"] == "both":
                    ex.check(x["input"], x["proof"])
                    library.append(dict(radius=x["input"]["delta"], proof=x["proof"]))
            targets[str(load)] = dict(entry=m, examples=library)
        cases.append(
            dict(
                ghz=str(float(F(raw[0]) / 10**9)),
                defaultLoad=item["load"],
                repeat=item["repeat_upper"],
                repeatLo=item["repeat_lower"],
                name=info["member"],
                sha=info["sha256"],
                positiveIndex=item["positive_index"],
                targets=targets,
            )
        )
    return dict(
        cases=cases,
        source={
            k: source[k]
            for k in ("authors", "source", "license", "changes", "archive_sha256")
        },
    )


def field():
    import transfer_audit

    x = ex.load_json(BASE / "disks/transfer/results.json")
    transfer_audit.audit(x)
    files = x["design"]["files"]
    rows = {}
    for r in x["design"]["census"]:
        m = files[r["file"]]
        k = (m["group"], m["family"], m["subgroup"], r["load"], r["radius"])
        a = rows.setdefault(k, [0] * 13)
        a[0] += 1
        for i, col in enumerate(("bad", "low", "high", "pair", "hard"), 1):
            a[i] += r[col]
    # Only aggregate counts in the viewer. Retain the source groups for
    # subsetting, and no numerical observations or per-device coefficients.
    for r in x["hard"]:
        a = rows[(r["group"], r["family"], r["subgroup"], r["load"], r["radius"])]
        assert r["valid"]
        a[{"both": 6, "clear": 7, "short": 8}[r["label"]]] += 1
        a[9] += int(r["new_stable"])
        a[10] += int(r["new_stable"] and r["label"] in r["adjacent"])
        a[11] += int(r["local"])
        a[12] += int(r["conic"] == r["label"])
    result = [list(key) + a for key, a in sorted(rows.items())]
    assert len(result) == 48
    return result


def render():
    obj = data()
    obj["field"] = field()
    data_string = json.dumps(
        obj, ensure_ascii=True, sort_keys=True, separators=(",", ":")
    ).replace("<", r"\u003c")
    html = (HERE / "index.html").read_text(encoding="utf-8")
    for marker, body in (
        ("STYLE", (HERE / "style.css").read_text(encoding="utf-8")),
        ("CERTIFICATES", data_string),
        ("PROOF", (HERE / "proof.js").read_text(encoding="utf-8")),
        ("APP", (HERE / "app.js").read_text(encoding="utf-8")),
    ):
        key = "@@" + marker + "@@"
        assert html.count(key) == 1
        html = html.replace(key, body.rstrip())
    assert "@@" not in html and "fetch(" not in html
    return html.encode("utf-8")


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    buf = render()
    target = BASE / "PortBounds.html"
    if args.check:
        assert target.read_bytes() == buf
    else:
        target.write_bytes(buf)
    print(target.name, len(buf), hashlib.sha256(buf).hexdigest())


if __name__ == "__main__":
    main()
