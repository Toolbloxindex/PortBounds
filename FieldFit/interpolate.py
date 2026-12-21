"""Two stable continuous-frequency examples for FIT.md.

No imports outside the standard library. The angular frequency x is normalized.
Each symmetric matrix is represented by (11, 12, 22). In a Y triple only, the
stored middle coordinate is Y12/sqrt(1-g*g). The X triples are unscaled.
"""
from __future__ import annotations

import cmath
import math
import sys

G = 1.0/3
R = 1-G*G
TAU2 = 0.1
A = math.sqrt(3)
INF = math.inf
I = complex(0, 1)
NODES = (-3, -1, 0, 1, 3)
C2 = (12, 4, 3, 4, 12)


def samples():
    # Order is the counterclockwise index of z=(x+i*sqrt(3))/(x-i*sqrt(3)).
    y_inf = (0j, 0j, -G+0j)
    y_zero = (0j, 0j, 1+0j)
    y_one = ((1+I*A)/7, (4+I*A)/7, (-1+I*A)/6)
    y_three = ((1-I*A)/8, (-3+I*A)/6, 1/5+0j)
    def partner(row):
        return tuple(v.conjugate() for v in row)
    return (y_inf, y_three, y_one, y_zero, partner(y_one), partner(y_three))


SIX = samples()
ROWS = dict(zip((INF, 3, 1, 0, -1, -3), SIX))
# The extra constraints are imposed at *unmeasured* frequencies only.
TWELVE = tuple(SIX[k//2] if k%2 == 0 else
               (0.5+0j, 0j, -G+0j) if k in (3, 9) else SIX[0]
               for k in range(12))


def to_original(y):
    a, b, d = y
    den = 1+G*d
    return (a-G*R*b*b/den, R*b/den, (d+G)/den)


def reflection(x):
    a, b, d = x
    return a+G*b*b/(1-G*d)


def norm2(x):
    """Spectral norm squared via the larger eigenvalue of X*X."""
    a, b, d = x
    p = abs(a)**2+abs(b)**2
    q = abs(a.conjugate()*b+b.conjugate()*d)
    r = abs(b)**2+abs(d)**2
    return (p+r+math.hypot(p-r, 2*q))/2


def zeta(x):
    if math.isnan(x):
        raise ValueError("Frequency must be a real number or infinity")
    if math.isinf(x):
        return 1+0j
    scale = max(abs(x), A)
    a, b = x/scale, A/scale
    return complex(a, b)/complex(a, -b)


def combine(rows, coeffs):
    # Accurate summation of a short complex list.
    def one(j):
        values = [w*row[j] for w, row in zip(coeffs, rows, strict=True)]
        return complex(math.fsum(v.real for v in values),
                       math.fsum(v.imag for v in values))
    return tuple(one(j) for j in range(3))


PHASES = tuple(zeta(x)**5 for x in NODES)


def passing(x):
    """Six-node all-frequency passing fit. Never form a high-order polynomial."""
    if math.isinf(x):
        return to_original(SIX[0])
    if x in ROWS:
        return to_original(ROWS[x])
    dist = [abs(x-node) for node in NODES]
    # Scale before taking any reciprocal, including for a subnormal distance.
    scale = min(1.0, *dist)
    nums = [c2*(scale/d)**2 for c2, d in zip(C2, dist, strict=True)]
    nums.append(scale*scale)
    total = math.fsum(nums)
    b = zeta(x)**5
    coeffs = [b*(n/total)/p for n, p in zip(nums, PHASES+(1+0j,), strict=True)]
    return to_original(combine(tuple(ROWS[j] for j in NODES)+SIX[:1], coeffs))


def fourier(x, rows):
    """Independent form using squared cardinal polynomials on roots of unity."""
    n = len(rows)
    z = zeta(x)
    coeffs = []
    for k in range(n):
        q = z*cmath.exp(-2j*math.pi*k/n)
        total = 0j
        for _ in range(n):
            total = 1+q*total
        coeffs.append((total/n)**2)
    return to_original(combine(rows, coeffs))


def violating(x):
    return fourier(x, TWELVE)


def main(args):
    targets = [float(t) for t in args] if args else [0, 1, A, 3, INF]
    print("Fixed real load g=1/3. Pass if squared input reflection <= 0.1.")
    print("Normalized angular frequency    passing fit    alternate fit")
    for x in targets:
        p = abs(reflection(passing(x)))**2
        q = abs(reflection(violating(x)))**2
        print(f"{x:28.12g} {p:14.9f} {q:16.9f}")


if __name__ == "__main__":
    main(sys.argv[1:])
