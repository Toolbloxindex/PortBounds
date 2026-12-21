"""Entirely synthetic parser tests and two earlier licensed examples."""

import collections, copy
from fractions import Fraction as F
import transfer
import transfer_audit as audit
import transfer_screen as screen
import replay as ex
import second
import solver
import touchstone as ts
import numpy as np


def no(fun, *args):
    try:
        fun(*args)
    except ValueError:
        return
    raise AssertionError("case should have been rejected")


def parser():
    grid = b"  ! Test\n # GHz S RI R 50! optical\r\n1 0.1 0.2 0.4 0.5 0.2 -1 -2.0e-1 -.7! end\n"
    mode, rows = ts.parse(grid)
    c = ts.context(rows[0], mode, 100)
    assert rows[0][0] == 10**9 and F(c["g"][0]) == F(1, 3)
    assert [[F(q) for q in z] for z in c["S"]] == [
        [F(1, 10), F(1, 5)],
        [F(1, 5), -1],
        [F(2, 5), F(1, 2)],
        [-F(1, 5), -F(7, 10)],
    ]
    for b in [
        grid.replace(b" 50", b" 75"),
        grid + grid,
        grid + b"1 0 0 0 0 0 0 0 0",
        grid + b"2 0 0 0 0 0 0 0",
        grid + b"2 0 0 0 0 0 inf 0 0",
        grid + b"2 0 0 0 0 0 0 nan 0",
        grid.replace(b" RI ", b" A "),
        grid.replace(b"GHz", b"mV"),
        grid.replace(b".7", b"1e555"),
        b"",
        b"1 2 3",
        b"\x00",
        grid.replace(b"G", b"Q"),
    ]:
        no(ts.parse, b)
    for k in ("ma", "db"):
        m, rows = ts.parse(
            f"# kHz S {k} R 50\n1 1 0 1 90 1 180 1 270\n".encode()
            if k == "ma"
            else b"# kHz S db R 50\n1 0 0 0 90 0 180 0 270\n"
        )
        assert rows[0][0] == 1000 and [
            [F(v) for v in x] for x in ts.convert_row(rows[0], m)
        ] == [[1, 0], [-1, 0], [0, 1], [0, -1]]
    print("parser and port order pass")


def methods():
    q = ex.load_json(ex.HERE.parent / "Reciprocal/certificates.json")["cases"]
    seen = []
    refused = 0
    for i, rec in enumerate(q):
        row = rec["rows"][-1]["row"]
        r = (F(row[0]), list(map(ts.numeric, row)), 1)
        for load in (25, 50, 100):
            for d in (1, 5):
                m = dict(ts.context(r, "ri", load), delta=str(F(d, 100)))
                a = ex.Instance.from_record(m)
                S, delta, g, tau = solver.arr(a)
                batch = np.array([S])
                screen.exercise(batch, load, d)
                p, _ = solver.solve(m)
                assert audit.check(m, p) == p["label"]
                for key in ("bind", "label"):
                    v = dict(p)
                    v[key] = "wrong"
                    for check in [ex.check, second.audit]:
                        no(check, m, v)
                        refused += 1
                if p["label"] not in ("both", "clear", "short"):
                    continue
                v = copy.deepcopy(p)
                v["points"][0][0] = 10 * ex.UNIT
                for check in [ex.check, second.audit]:
                    no(check, m, v)
                    refused += 1
                prior = screen.prior(batch, np.array([0]), load, d)[0]
                z = dict(
                    id="demo",
                    input=m,
                    native=solver.record(S, F(d, 100), F(load - 50, load + 50)),
                    index=i,
                    file=i,
                    family="eg",
                    group="example",
                    subgroup="example",
                    adjacent=[],
                    load=load,
                    radius=d,
                    member="eg",
                    positive_row=1,
                    expect=None,
                    prior=prior,
                )
                pub, x = transfer.evaluate(z, True, collections.Counter())
                audit.one(pub, x)
                assert (
                    pub["valid"]
                    and not pub["conflict"]
                    and not pub["error"]
                    and pub["conic"] == pub["label"]
                )
                seen.append(pub["label"])
    assert "both" in seen and len(seen) >= 4 and refused > 40
    print("Earlier controls", collections.Counter(seen), "rejected", refused)


if __name__ == "__main__":
    assert __debug__
    parser()
    methods()
