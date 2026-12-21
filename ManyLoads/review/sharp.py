"""Explore the exact attenuation limit after the registered stress test.

No root finding or non-rational arithmetic. Given delta=d^2, only |q_d| matters
for the principal minors and load comparisons. Requires verify.py alongside.
"""
from verify import model, Poly, verify, inequalities
from math import isqrt


def scaled(delta):
    A, B, C, H = model(0)
    W = H.norm2()
    x, y, z = [p.norm2() for p in (A, B, C)]
    s = Poly([0, 1])
    U = (s**4 + 4*s**2 + 1).norm2()
    V = U + delta*(s**3 + s).norm2()
    # |q|^2=U/V. Clear V^2. The second minor uses one extra V to
    # facilitate cross-checking against the polynomial with actual d.
    yield "passivity11", W*V**2 - U**2*x - U*V*y
    yield "passivity22", (W-z)*V**2 - U*V*y
    yield "passivity_det", W**2*V**2 - W*(U**2*x + 2*U*V*y + V**2*z) + U**2*(A*C-B**2).norm2()
    for sign, num, den in ((1, 3, 5), (-1, 1, 7)):
        J = 2*H - sign*C
        lhs = A*J + sign*B**2
        rhs = H*J
        yield f"load{sign:+d}/2", num**2*rhs.norm2()*V**2 - den**2*lhs.norm2()*U**2


def main():
    if not __debug__:
        raise SystemExit("Assertions required")
    s = Poly([0, 1])
    for delta in [64, 100, 101, 102, 103, 121, 256]:
        print("delta", delta)
        ok = True
        d = isqrt(delta)
        full = dict(inequalities(d)) if d*d == delta else None
        for name, p in scaled(delta):
            if full:
                scale = (s**4 + d*s**3 + 4*s**2 + d*s + 1).norm2()
                if name in ("passivity11", "passivity22"):
                    assert full[name] == p
                else:
                    assert full[name] == p*scale**2
            if name == "passivity_det":
                assert p[0] == 0
                print("  determinant linear term", p[1])
            passed, msg = verify(p)
            print("  ", name, "pass" if passed else "fail", msg)
            ok = ok and passed
        print("  all", ok)


if __name__ == "__main__":
    main()
