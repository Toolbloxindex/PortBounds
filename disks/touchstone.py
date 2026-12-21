"""Conservative two-port Touchstone 1.x input. Standard library only.

One numerical row per line with an explicit equal 50 ohm reference. Never
infer a format from an extension, repair a row or execute file contents.
"""

from fractions import Fraction as F
import re
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
from pathlib import Path
import math
import hashlib

import replay as ex


PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862")
LATTICE = D("1e-14")
UNITS = {"hz": 1, "khz": 1000, "mhz": 10**6, "ghz": 10**9}
ORDER = (1, 5, 3, 7)
REAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]{1,3})?\Z")


def numeric(t):
    if not (0 < len(t) <= 96 and REAL.fullmatch(t)):
        raise ValueError(f"unrecognized real coefficient {t[:30]!r}")
    v = D(t)
    if not v.is_finite() or (v and abs(v.adjusted()) > 128):
        raise ValueError("out-of-range coefficient")
    return v


def convert(x, y, kind):
    if kind == "ri":
        if abs(x) > 1000 or abs(y) > 1000:
            raise ValueError("implausible linear amplitude")
        return [str(x), str(y)]
    if not ((kind == "ma" and 0 <= x <= 1000) or (kind == "db" and -240 <= x <= 60)):
        raise ValueError("unsupported magnitude or dB range")
    if abs(y) > 10**7:
        raise ValueError("unsupported phase range")
    with localcontext() as c:
        c.prec = 64
        c.rounding = ROUND_HALF_EVEN
        theta = y % D(360)
        if theta > 180:
            theta -= D(360)
        if theta < -180:
            theta += D(360)
        z = theta * PI / D(180)
        a, b = D(1), z
        u, v = a, b
        for j in range(1, 49):
            a *= -(z * z) / D(2 * j * (2 * j - 1))
            b *= -(z * z) / D(2 * j * (2 * j + 1))
            u += a
            v += b
        r = D(10) ** (x / 20) if kind == "db" else x
        return [format((r * t).quantize(LATTICE), "f") for t in (u, v)]


def parse(raw):
    if len(raw) > 24 * 2**20:
        raise ValueError("files above 24 MiB are not supported")
    contents = raw.removeprefix(b"\xef\xbb\xbf").decode("latin1")
    kind = None
    rows = []
    previous = None
    for i, line in enumerate(contents.splitlines(), 1):
        p = line.split("!")[0].strip()
        if not p:
            continue
        if p.startswith("#"):
            fields = p[1:].lower().split()
            if (
                kind
                or len(fields) != 5
                or fields[0] not in UNITS
                or fields[1] != "s"
                or fields[2] not in ("ri", "db", "ma")
                or fields[3] != "r"
                or numeric(fields[4]) != 50
            ):
                raise ValueError(
                    f"line {i} requires exactly one explicit # UNIT S RI|MA|DB R 50"
                )
            unit, kind = fields[0], fields[2]
            continue
        if kind is None:
            raise ValueError(
                f"line {i} precedes option line, or file is not supported Touchstone 1.x"
            )
        x = p.split()
        if len(x) != 9:
            raise ValueError(f"line {i} requires 9 values in standard two-port order")
        values = list(map(numeric, x))
        f = F(values[0]) * UNITS[unit]
        if f < 0 or (previous is not None and f <= previous):
            raise ValueError(
                f"line {i} frequency must increase strictly in a nonnegative sweep"
            )
        previous = f
        rows.append((f, values, i))
    if not rows or len(rows) > 200000:
        raise ValueError("need between 1 and 200000 rows")
    return kind, rows


def convert_row(row, kind):
    f, v, i = row
    return [convert(v[k], v[k + 1], kind) for k in ORDER]


def read(path):
    p = Path(path)
    if not p.is_file() or p.stat().st_size > 24 * 2**20:
        raise ValueError("provide a local file up to 24 MiB")
    raw = p.read_bytes()
    kind, rows = parse(raw)
    return dict(sha256=hashlib.sha256(raw).hexdigest(), kind=kind, n=len(rows)), rows


def context(row, kind, load, tau2=F(1, 10)):
    load = F(load)
    if load <= 0:
        raise ValueError("a positive resistance is required")
    g = (load - 50) / (load + 50)
    return dict(S=convert_row(row, kind), g=[str(g), 0], tau2=str(tau2))
