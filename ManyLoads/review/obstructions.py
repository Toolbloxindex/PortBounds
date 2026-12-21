"""Exact dual certificate for six diagonal loads. No packages or downloads.

Run python -B -S obstructions.py. A jet means the derivative in real omega.
The 3-port certificate tests all entries independently, even without imposing
reciprocity on the hypothetical jet.
"""
from fractions import Fraction as F


class C:
    """Gaussian rationals."""
    def __init__(self, x=0, y=0):
        if isinstance(x, C):
            assert y == 0
            self.r, self.i = x.r, x.i
        else:
            assert isinstance(x, (int, F)) and isinstance(y, (int, F))
            self.r, self.i = F(x), F(y)

    def bar(self):
        return C(self.r, -self.i)

    def abs2(self):
        return self.r**2 + self.i**2

    def __eq__(self, other):
        b = C(other)
        return self.r == b.r and self.i == b.i

    def __add__(self, other):
        b = C(other)
        return C(self.r + b.r, self.i + b.i)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.r, -self.i)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = C(other)
        return C(self.r*b.r - self.i*b.i, self.i*b.r + self.r*b.i)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = C(other)
        q = self*b.bar()
        return C(q.r/b.abs2(), q.i/b.abs2())


I = C(0, 1)
H = F(1, 2)


def wave(X, g):
    """Incident vector q=(1,t) and scalar output. X has 2 or 3 ports."""
    assert all(abs(u) < 1 for u in g)
    if len(g) == 1:
        t = [g[0]*X[1][0]/(1-g[0]*X[1][1])]
    else:
        a, b = 1-g[0]*X[1][1], -g[0]*X[1][2]
        c, d = -g[1]*X[2][1], 1-g[1]*X[2][2]
        u, v = g[0]*X[1][0], g[1]*X[2][0]
        det = a*d-b*c
        t = [(u*d-b*v)/det, (a*v-c*u)/det]
    q = [C(1)] + t
    out = [sum(w*z for w, z in zip(r, q, strict=True)) for r in X]
    assert all(u*y == z for u, y, z in zip(g, out[1:], t, strict=True))
    return q, out[0]


def check_three():
    X = [[C(), C(H), C(H)], [C(H), I*H, -I*H], [C(H), -I*H, I*H]]
    # X^*X restricted to (e1,e2+e3,e2-e3) has eigenvalues (1/2,1/2,1).
    for v, eig in [([1, 0, 0], H), ([0, 1, 1], H), ([0, 1, -1], 1)]:
        out = [sum(z*u for z, u in zip(r, v)) for r in X]
        assert [sum(z.bar()*u for z, u in zip(r, out)) for r in X] == [C(eig*u) for u in v]
    coeff = [[C() for _ in X] for _ in X]
    for sign in [1, -1]:
        a, b = sign*F(5, 13), sign*F(5, 6)
        for g, w in [((a, a), -312*sign), ((b, 0), 169*sign), ((0, b), 169*sign)]:
            q, y = wave(X, g)
            assert y.abs2() == F(5, 26)**2
            print("load", tuple(map(str, g)), "Gamma", y.r, "+ i", y.i, "weight", w)
            for i in range(3):
                for j in range(3):
                    coeff[i][j] += w*y.bar()*q[i]*q[j]
    # The sum of w Re(conj(Gamma) Gamma') must vanish.
    # It equals (1500/169) Re(v^T X' v) for v=(0,1,-1)/sqrt(2).
    v = [0, 1, -1]
    for j in range(3):
        for k in range(3):
            assert coeff[j][k] == F(750, 169)*v[j]*v[k]
    print("3-port exact relation holds on all 18 real jet coordinates.")


def check_two():
    # Optional independent obstruction if the observed port can change.
    X = [[I*H, I*H], [I*H, I*H]]
    data = [(F(0), H), (F(7, 12), F(12, 25)), (F(9, 20), F(20, 41))]
    # A matrix of stationarity coefficients for s=i, ordered as real and
    # imaginary parts of X11, X12, X22. Reciprocity is imposed.
    rows = []
    for g, cap in data:
        q, y = wave(X, [g])
        assert y.abs2() == cap**2
        u, v = q
        for a, b in [(u, v), (v, u)]:
            line = [y.bar()*a*a, 2*y.bar()*a*b, y.bar()*b*b]
            rows.append([w for z in line for w in (z.r, -z.i)])
    # Show that every jet in the nullspace has Re f'=0.
    goal = [H, 0, 1, 0, H, 0]
    for col in range(6):
        k = next((i for i, row in enumerate(rows) if row[col]), None)
        if k is None:
            continue
        pivot = rows.pop(k)
        scaled = [v/pivot[col] for v in pivot]
        for r in rows + [goal]:
            w = r[col]
            for i, v in enumerate(scaled):
                r[i] -= w*v
    assert goal == [0]*6
    print("2-port switched-observation jet relation holds exactly.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    check_three()
    check_two()
