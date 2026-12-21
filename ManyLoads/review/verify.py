"""Exact simultaneous load and passivity certificate. Python 3.10+ standard library.

Run python -B -S verify.py. Coefficients are integers in ascending powers.
The attenuation d=0 denotes the undamped core, with removable factors omitted.
"""
from fractions import Fraction
from itertools import zip_longest
from math import comb, lcm


class Poly(tuple):
    """Integer polynomials in one variable."""
    def __new__(cls, coeffs):
        v = list(coeffs)
        while len(v) > 1 and v[-1] == 0:
            v.pop()
        assert v and all(type(x) is int for x in v)
        return super().__new__(cls, v)

    def __add__(self, other):
        if type(other) is int:
            other = (other,)
        return Poly(x + y for x, y in zip_longest(self, other, fillvalue=0))

    __radd__ = __add__

    def __neg__(self):
        return Poly(-v for v in self)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if type(other) is int:
            return Poly(x * other for x in self)
        v = [0] * (len(self) + len(other) - 1)
        for j, x in enumerate(self):
            for k, y in enumerate(other):
                v[j + k] += x * y
        return Poly(v)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        out = Poly([1])
        for _ in range(n):
            out = out * self
        return out

    def eval(self, x):
        out = 0
        for v in self[::-1]:
            out = out * x + v
        return out

    def times_i(self):
        """Real and imaginary parts at i, with integer arithmetic."""
        return (sum(self[::4]) - sum(self[2::4]), sum(self[1::4]) - sum(self[3::4]))

    def norm2(self):
        """Return |p(i sqrt(t))|^2 as a polynomial in t."""
        def part(values):
            return Poly([v * (-1)**j for j, v in enumerate(values)] or [0])
        return part(self[::2])**2 + Poly([0, 1]) * part(self[1::2])**2


def model(d):
    # F = P/T, R_k = P + kT, q_d = P/R_d. For the chosen data,
    # phi_0=U/R_3^2, i(phi_+ - phi_-)=V/R_3^2, correction=R_12/R_6.
    s = Poly([0, 1])
    P = s**4 + 4*s**2 + 1
    T = s**3 + s
    def R(k):
        return P + k*T
    U, V = (s**2 + 1)**2, 2*s**3*(s**2 - 1)
    p, q = (P, R(d)) if d else (Poly([1]), Poly([1]))
    H = 21*R(3)**2*R(6)*q**2
    A = (7*U + 3*V)*R(12)*p**2
    B = 14*U*R(12)*p*q
    C = (7*U*R(12) + 21*V*R(6))*q**2
    # Hurwitz determinants for R_k=s^4+k s^3+4s^2+k s+1.
    # Their values are k, 3k, 2k^2, 2k^2 for k>0.
    assert type(d) is int and d >= 0
    assert H[0] and 3*A[0] == 3*C[0] == H[0] and 3*B[0] == 2*H[0]
    assert H.times_i() != (0, 0)
    assert (7*A - s*H).times_i() == (C - s*H).times_i() == B.times_i() == (0, 0)
    assert max(map(len, (A, B, C))) < len(H)
    return A, B, C, H


def inequalities(d):
    A, B, C, H = model(d)
    W = H.norm2()
    x, y, z = [p.norm2() for p in (A, B, C)]
    # Principal minors of H*H I - [A B;B C]^* [A B;B C].
    yield "passivity11", W - x - y
    yield "passivity22", W - y - z
    yield "passivity_det", W**2 - W*(x + 2*y + z) + (A*C - B**2).norm2()
    for sign, num, den in ((1, 3, 5), (-1, 1, 7)):
        # g=sign/2. Once passivity holds, |C/H|<=1, hence J never vanishes.
        J = 2*H - sign*C
        lhs = A*J + sign*B**2
        rhs = H*J
        yield f"load{sign:+d}/2", num**2*rhs.norm2() - den**2*lhs.norm2()


def remove_roots(p):
    """Remove t^k and (t-1)^(2j), both nonnegative on [0,infinity)."""
    assert p != (0,)
    k = 0
    while p[0] == 0:
        k += 1
        p = Poly(p[1:])
    j = 0
    while p.eval(1) == 0:
        v = []
        acc = 0
        for y in reversed(p[1:]):
            acc += y
            v.append(acc)
        q = Poly(v[::-1])
        assert q * Poly([-1, 1]) == p
        j += 1
        p = q
    assert j % 2 == 0
    return p, k, j


def split(values):
    """Midpoint de Casteljau subdivision with one positive common scale."""
    n = len(values) - 1
    left, right = [], []
    while values:
        left.append(values[0] << (len(values)-1))
        right.append(values[-1] << (len(values)-1))
        values = [u+v for u, v in zip(values, values[1:])]
    assert left[-1] == right[-1] and len(left) == n + 1
    return left, right[::-1]


def verify(p):
    # For t=u/(1-u), (1-u)^n p(t) has Bernstein coefficients
    # p[k]/binom(n,k). Positive coefficients certify a positive polynomial.
    rem, k, j = remove_roots(p)
    n = len(rem) - 1
    scale = lcm(*(comb(n, i) for i in range(n+1)))
    start = [v*(scale//comb(n, i)) for i, v in enumerate(rem)]
    todo = [(start, 0, 0)]
    count, depth = 0, 0
    while todo:
        b, ix, level = todo.pop()
        if min(b) > 0:
            count += 1
            depth = max(depth, level)
            continue
        assert level < 40, "inconclusive positivity test"
        l, r = split(b)
        if l[-1] < 0:
            u = Fraction(2*ix+1, 2**(level+1))
            t = u/(1-u)
            assert rem.eval(t) < 0
            if p.eval(t) < 0:
                return False, f"negative at omega^2={t}"
        todo.extend([(l, 2*ix, level+1), (r, 2*ix+1, level+1)])
    return True, f"roots 0^{k} 1^{j}, residual degree {n}, leaves {count}, depth {depth}"


def main():
    if not __debug__:
        raise SystemExit("Assertions required")
    for d in [0] + [2**j for j in range(13)]:
        print(f"d={d} common degree={len(model(d)[-1])-1}")
        ok = True
        for name, p in inequalities(d):
            passed, msg = verify(p)
            print("  ", name, "pass" if passed else "fail", msg)
            ok = ok and passed
        if ok:
            print("Simultaneous all-axis certificate, d =", d)
            return
    raise AssertionError("no passing model")


if __name__ == "__main__":
    main()
