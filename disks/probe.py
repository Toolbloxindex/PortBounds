"""Prove a two-port decision at an exact frequency or compute a switch radius."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

import replay as ex
import near
import touchstone as ts


def select(args):
    if args.load <= 0 or not 0 < args.power < 1:
        raise ValueError(
            "load must be positive and allowable reflected power between zero and one"
        )
    if args.demo is not None:
        if args.hz is not None:
            raise ValueError("a bundled example already fixes the frequency")
        rows = ex.load_json(ex.HERE.parent / "Reciprocal/certificates.json")["cases"]
        z = rows[args.demo - 1]["rows"][-1]
        r = z["row"]
        f = F(r[0])
        entry = (f, list(map(ts.numeric, r)), 1)
        return (
            ts.context(entry, "ri", args.load, args.power),
            f,
            dict(
                measurement="Ausden et al., Zenodo 22658069, CC BY 4.0",
                member=z["member"],
                member_sha256=z["sha256"],
                positive_index=rows[args.demo - 1]["positive_index"],
            ),
        )
    if args.hz is None or args.hz <= 0:
        raise ValueError("give an exact positive --hz frequency in the file")
    metadata, rows = ts.read(args.file)
    hits = [r for r in rows if r[0] == args.hz]
    if len(hits) != 1:
        raise ValueError(
            "no exact positive frequency match, no interpolation performed"
        )
    r = hits[0]
    return (
        ts.context(r, metadata["kind"], args.load, args.power),
        r[0],
        dict(metadata, line=r[2]),
    )


def write(path, result):
    if path:
        # Never replace the measurement or a previous evidence record.
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--file", type=Path, help="local two-port Touchstone 1.x")
    source.add_argument(
        "--demo",
        type=int,
        choices=[1, 2],
        help="one of the two measured through records",
    )
    parser.add_argument(
        "--hz",
        type=ex.number,
        help="required with --file, exact positive frequency in Hz",
    )
    parser.add_argument(
        "--load",
        type=ex.number,
        required=True,
        help="real terminating resistance at port 2, in ohms",
    )
    parser.add_argument(
        "--power",
        type=ex.number,
        default=F(1, 10),
        help="maximum reflected power fraction, default 1/10",
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--radius", type=ex.number, help="positive absolute spectral-norm budget"
    )
    mode.add_argument(
        "--margins",
        action="store_true",
        help="enclose the minimum admissible and disagreement radii",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="new local JSON certificate including the selected matrix",
    )
    args = parser.parse_args()
    try:
        if (ex.HERE.parent / "PAUSE").exists():
            raise ValueError("resource pause")
        c, f, src = select(args)
        print(
            f"Frequency {f} Hz, 50 ohm reference, {args.load} ohm load, power limit {args.power}"
        )
        print(json.dumps(src, sort_keys=True))
        if args.margins:
            import margin

            evidence, log = margin.solve(c)
            a, b, l, h = near.bracket(evidence)
            print(f"Least admissible error in [{float(a):.12f}, {float(b):.12f}]")
            print(f"Onset of disagreement in [{float(l):.12f}, {float(h):.12f}]")
            print(f"First supported side {evidence['first']['side']}")
            write(args.out, evidence)
            return
        if args.radius <= 0:
            raise ValueError("positive error budget required")
        import solver

        record = dict(c, delta=str(args.radius))
        p, stats = solver.solve(record)
        status = ex.check(record, p)
        if args.power == ex.LIMIT:
            import second

            second.audit(record, p)
        result = {"input": record, "proof": p, "frequency_hz": str(f), "source": src}
        explanation = {
            "clear": "Every admissible model clears the mask.",
            "short": "Every admissible model falls short of the mask.",
            "both": "Two admissible models give opposite answers.",
            "empty": "No reciprocal contraction is within the stated budget.",
            "open": "The evidence does not settle this case.",
        }
        print(status.upper(), explanation[status])
        for i, v in enumerate(p["points"]):
            s = ex.Instance.from_record(record)
            ratio = ex.reflection(ex.matrix(v), s.g)
            print(f"Model {i + 1}, reflected power {float(ratio):.12g}")
        print(
            "Conditional on the chosen error model at this frequency. No statistical coverage is implied."
        )
        write(args.out, result)
        if status == "open":
            raise SystemExit(2)
    except (ValueError, ArithmeticError, OSError) as exc:
        raise SystemExit(f"No conclusion. {exc}") from exc


if __name__ == "__main__":
    main()
