"""Run local PortBounds checks. No network, hardware access or fitting required."""

from pathlib import Path
import argparse, os, sys, subprocess, shutil, tempfile, time, json

BASE = Path(__file__).resolve().parent


def run(name, *args, numeric=False, expect=0, js=False, workdir=BASE):
    exe = shutil.which("node") if js else sys.executable
    if not exe:
        raise SystemExit("Install Node.js for the optional JavaScript checks.")
    command = (
        [exe]
        + ([] if js else ["-B"] + ([] if numeric else ["-S"]))
        + [name, *map(str, args)]
    )
    stamp = time.monotonic()
    p = subprocess.run(
        command,
        cwd=workdir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        encoding="utf-8",
        errors="replace",
        timeout=600,
    )
    if p.returncode != expect:
        print(p.stdout)
        raise SystemExit(f"Unexpected exit {p.returncode} for {name} {args!r}")
    print(f"PASS {name:37s} {time.monotonic() - stamp:5.1f} s", flush=True)
    return p.stdout


def probe():
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "fixed.json"
        report = run(
            "disks/probe.py",
            "--demo",
            "1",
            "--load",
            25,
            "--radius",
            0.05,
            "--out",
            path,
            numeric=True,
        )
        assert "BOTH" in report and "both" in run("disks/replay.py", "--file", path)
        q = json.loads(path.read_bytes())
        q["input"]["delta"] = "1/100000"
        bad = path.with_name("altered.json")
        bad.write_text(json.dumps(q), encoding="utf-8")
        assert "wrong input or version" in run(
            "disks/replay.py", "--file", bad, expect=1
        )
        s = path.with_name("measured.s2p")
        first = json.loads((BASE / "Reciprocal/certificates.json").read_bytes())[
            "cases"
        ][1]
        point = first["rows"][-1]["row"]
        s.write_text("# Hz S RI R 50\n" + " ".join(point) + "\n", encoding="ascii")
        before = s.read_bytes()
        v = path.with_name("bracket.json")
        args = ["--file", s, "--hz", point[0], "--load", 100, "--margins"]
        report = run("disks/probe.py", *args, "--out", v, numeric=True)
        assert "0.02385847" in report
        assert "both" in run("disks/near.py", v, "0.05")
        assert "No conclusion" in run(
            "disks/probe.py", *args, "--out", s, numeric=True, expect=1
        )
        assert before == s.read_bytes()
        args[3] = "10"
        assert "no exact positive frequency" in run(
            "disks/probe.py", *args, numeric=True, expect=1
        )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--numeric",
        action="store_true",
        help="also run CPU experiments with requirements.txt",
    )
    cli.add_argument(
        "--viewer",
        action="store_true",
        help="also run local JavaScript checks with Node",
    )
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("enable assertions")
    for x in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "RAYON_NUM_THREADS",
    ):
        os.environ[x] = "1"
    os.environ["PYTHONUTF8"] = "1"
    for cmd in [
        "disks/near.py",
        "disks/replay.py",
        "disks/transfer_audit.py",
        "viewer/build.py --check",
        "Reciprocal/check_certificates.py",
        "Reciprocal/decimal_projection.py",
        "Reciprocal/exact_check.py",
        "RowProjection/exact.py",
        "RowProjection/exact_split.py",
        "RowProjection/interior.py",
        "ManyLoads/check.py --check",
        "ManyLoads/review/verify.py",
        "ManyLoads/review/sharp.py",
        "ManyLoads/review/obstructions.py",
    ]:
        run(*cmd.split())
    for name in (
        "interpolate",
        "check_interpolation",
        "check_localization",
        "obstruction",
    ):
        run(name + ".py", workdir=BASE / "FieldFit")
    if args.viewer:
        run("viewer/test.cjs", js=True)
        run("check_viewer.py", workdir=BASE / "FieldFit")
    if args.numeric:
        for cmd in [
            "disks/tests.py",
            "disks/transfer_tests.py",
            "disks/transfer.py integrity",
            "Reciprocal/limit_test.py",
            "Reciprocal/reciprocal_test.py",
            "Reciprocal/returns_test.py",
            "RowProjection/trial.py --check",
            "RowProjection/check_split.py --check",
        ]:
            rel, *rest = cmd.split()
            sub, file = rel.split("/")
            run(file, *rest, numeric=True, workdir=BASE / sub)
        probe()
    print(
        "All requested offline checks passed. For per-file measurement replay see disks/RESULTS.md."
    )


if __name__ == "__main__":
    main()
