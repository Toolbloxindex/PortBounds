"""Pinned inputs, duplicate detection and fixed grid for replication."""

from pathlib import Path
import csv, io, zipfile
import numpy as np
import cohort as c
import touchstone as ts

HERE = Path(__file__).resolve().parent
SOURCES = HERE / "transfer/inputs.csv"


def trace(f, M):
    a = np.column_stack([f, M.reshape(-1, 4).real, M.reshape(-1, 4).imag]).astype("<f8")
    return c.sha(a.tobytes())


def manifest():
    with SOURCES.open(encoding="utf-8", newline="") as stream:
        r = list(csv.DictReader(stream))
    assert len(r) == len({p["key"] for p in r}) == 18
    return r


def pinned(root):
    for r in manifest():
        x = root / r["key"]
        assert (
            x.stat().st_size == int(r["size"]) and c.sha(x.read_bytes()) == r["sha256"]
        ), r["key"]


def extract(root):
    pinned(root)
    c.avx_inventory.cache = root
    old = set()
    for family in range(5):
        z, _, names = c.avx_inventory.chosen(family)
        with z:
            for n in names:
                f, M, _ = c.sr.read(z.read(n))
                old.add(trace(f, M))
    assert len(old) == 49
    pool = []
    for j in range(5):
        z, num, used = c.avx_inventory.chosen(j)
        with z:
            rows = sorted(
                n for n in z.namelist() if n.lower().endswith(".s2p") and n not in used
            )
            assert len(rows) == len(set(rows)) == num - len(used)
            for n in rows:
                assert z.getinfo(n).file_size < 2_000_000
                pool.append(("avx", f"avx{j}", f"avx{j}", z.read(n)))
    assert len(pool) == 104
    with zipfile.ZipFile(root / "new_VNA_Spectra.zip") as z:
        names = sorted(n for n in z.namelist() if n.lower().endswith(".s2p"))
        assert len(names) == 15
        for n in names:
            assert z.getinfo(n).file_size < 600_000
            pool.append(("clay", "clay", "clay", z.read(n)))
    for r in manifest()[6:]:
        fn = r["key"]
        assert fn.endswith(".S2P")
        level = (
            "reference" if "THRU" in fn else ("device1" if "_1_" in fn else "device2")
        )
        pool.append(("lab", "switch", level, (root / fn).read_bytes()))
    assert len(pool) == 131
    return pool, old


def read_all(root):
    pool, old = extract(root)
    filled = set(old)
    files = []
    rows = []
    values = []
    for j, (group, fam, level, raw) in enumerate(pool):
        meta = dict(file=j, group=group, family=fam, subgroup=level, member=c.sha(raw))
        files.append(meta)
        try:
            f, M, details = c.sr.read(raw)
            assert 0 < len(f) == len(M)
            key = trace(f, M)
            meta.update(points=len(f), trace_id=key, format=details["mode"])
            if key in filled:
                meta["status"] = "duplicate_old" if key in old else "duplicate_new"
                continue
            if group == "avx":
                assert details["mode"] == "db"
                d = c.dbrows(raw)
                assert len(d) == len(f)
            else:
                kind, grid = ts.parse(raw)
                assert kind == "ri" and not details["flags"]
                d = [r for r in grid if r[0] > 0]
                assert len(d) == len(f)
                assert all(
                    abs(float(a[0]) - v) <= 1e-12 * max(1, v)
                    for a, v in zip(d, f, strict=True)
                )
            indices = (
                np.arange(len(f))
                if len(f) <= 401
                else np.linspace(0, len(f) - 1, 401).astype(int)
            )
            samples = [(j, int(k), d[int(k)]) for k in indices]
        except (
            ValueError,
            TypeError,
            ArithmeticError,
            AssertionError,
            IndexError,
        ) as err:
            meta.update(status="unsupported", reason=type(err).__name__)
            continue
        filled.add(key)
        meta.update(status="used", sampled=len(samples), start=len(rows))
        rows.extend(samples)
        values.append(M[indices])
    return files, rows, np.concatenate(values)


def canonical(meta, row):
    return c.canonical(row) if meta["group"] == "avx" else ts.convert_row(row, "ri")


def fetch(root):
    """Fixed HTTPS list, verify size and digest before writing an input file."""
    import requests, time, urllib.parse

    root.mkdir(exist_ok=True, parents=True)
    for r in manifest():
        path = root / r["key"]
        if path.exists():
            if (
                path.stat().st_size != int(r["size"])
                or c.sha(path.read_bytes()) != r["sha256"]
            ):
                raise ValueError(f"{path.name} differs")
            continue
        url = r["url"]
        u = urllib.parse.urlsplit(url)
        assert u.scheme == "https" and u.hostname in (
            "www.kyocera-avx.com",
            "zenodo.org",
        )
        print("request", r["key"], flush=True)
        b = io.BytesIO()
        with requests.get(url, timeout=(20, 90), stream=True) as resp:
            resp.raise_for_status()
            for chunk in resp.iter_content(65536):
                if b.tell() + len(chunk) > int(r["size"]):
                    raise ValueError("unexpected archive size")
                b.write(chunk)
        data = b.getvalue()
        if c.sha(data) != r["sha256"] or len(data) != int(r["size"]):
            raise ValueError("archive changed")
        with path.open("xb") as dest:
            dest.write(data)
        time.sleep(1.0)
    pinned(root)
