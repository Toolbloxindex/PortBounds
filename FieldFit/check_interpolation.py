"""Independent exact checks and floating stress for the examples in FIT.md."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
import math
import interpolate as demo


@dataclass(frozen=True)
class K:
    """Rational real part plus rational multiple of i*sqrt(3)."""
    a: F = F(0)
    b: F = F(0)

    def __post_init__(self):
        if not isinstance(self.a, (int, F)) or not isinstance(self.b, (int, F)):
            raise ValueError("An exact coefficient is required")
        object.__setattr__(self, "a", F(self.a))
        object.__setattr__(self, "b", F(self.b))

    def __add__(self, rhs):
        q = cast(rhs)
        return K(self.a+q.a, self.b+q.b)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b)

    def __sub__(self, rhs):
        return self + (-cast(rhs))

    def __rsub__(self, lhs):
        return cast(lhs) + (-self)

    def __mul__(self, rhs):
        q = cast(rhs)
        return K(self.a*q.a-3*self.b*q.b, self.a*q.b+self.b*q.a)

    __rmul__ = __mul__

    def __truediv__(self, rhs):
        q = cast(rhs)
        return (self*q.bar()) * (1/q.normsq())

    def __rtruediv__(self, lhs):
        return cast(lhs) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        p = K(1)
        for _ in range(n):
            p *= self
        return p

    def bar(self):
        return K(self.a, -self.b)

    def normsq(self):
        return self.a**2+3*self.b**2

    def approximate(self):
        return complex(float(self.a), math.sqrt(3)*float(self.b))


def cast(x):
    return x if isinstance(x, K) else K(x)


ZERO = K()
ONE = K(1)
J = K(0, 1)
G = F(1,3)
H2 = F(8,9)
NODES = (None, 3, 1, 0, -1, -3)  # None denotes infinity
SCALE2 = {0:3, 1:4, -1:4, 3:12, -3:12}
Y = {None:(ZERO, ZERO, -K(G)),
     0:(ZERO, ZERO, ONE),
     1:((1+J)/7, (4+J)/7, (-1+J)/6),
     3:((1-J)/8, (-3+J)/6, ONE/5)}
for node in (1, 3):
    Y[-node] = tuple(q.bar() for q in Y[node])


def change_back(y):
    a,b,d = y
    den = 1+G*d
    assert den.normsq() >= (1-G)**2
    return a-G*H2*b*b/den, H2*b/den, (d+G)/den


def change_forward(x):
    a,b,d = x
    den = 1-G*d
    assert den.normsq() >= (1-G)**2
    return a+G*b*b/den, b/den, (d-G)/den


def check_passive(triple, scale2, strict=False):
    a,b,d = triple
    p = 1-a.normsq()-scale2*b.normsq()
    u = 1-d.normsq()-scale2*b.normsq()
    det = p*u-scale2*(a.bar()*b + b.bar()*d).normsq()
    assert min(p,u,det)>=0
    if strict:
        assert min(p,u,det)>0


def z(x):
    return ONE if x is None else (x+J)/(x-J)


def cardinals(x):
    if x is None:
        return (ONE, ZERO, ZERO, ZERO, ZERO, ZERO)
    p = math.prod(x-k for k in SCALE2)
    squares = {j:c*math.prod(x-k for k in SCALE2 if k!=j)**2
               for j,c in SCALE2.items()}
    assert p*p+sum(squares.values()) == (x*x+3)**5
    den = (x-J)**10
    return (p*p/den,) + tuple(squares[j]/(den*z(j)**5) for j in NODES[1:])


def exact(x):
    phi = cardinals(x)
    # Check the alternative root-of-unity implementation without trigonometry.
    poly = tuple((sum((z(x)*z(j).bar())**t for t in range(6))/6)**2
                 for j in NODES)
    assert poly==phi
    if x in NODES:
        assert phi==tuple(ONE if x==j else ZERO for j in NODES)
    vals = tuple(sum(w*Y[j][h] for w,j in zip(phi,NODES,strict=True))
                 for h in range(3))
    check_passive(vals,H2,strict=x not in NODES)
    assert vals[0].normsq() <= F(1,10)
    fitted = change_back(vals)
    check_passive(fitted,F(1),strict=x not in NODES)
    assert change_forward(fitted)==vals
    if x is None:
        assert fitted==(ZERO,ZERO,ZERO)
    return fitted


def diff(x,y):
    return max(abs(a-b) for a,b in zip(x,y,strict=True))


def exact_checks():
    roots = tuple(z(j) for j in NODES)
    assert len(set(roots))==6 and all(q**6==ONE for q in roots)
    assert roots == tuple(roots[1]**j for j in range(6))
    # At z=i the two equal-weight phase-adjusted pairs each sum to -1/28.
    for left,right in ((1,2),(4,5)):
        assert sum(roots[k]*Y[NODES[k]][0] for k in (left,right)) == -K(F(1,28))
    assert F(-1,28)*F(4,9)==F(-1,63)
    assert abs(demo.reflection(demo.passing(math.sqrt(3)))+1j/63)<2e-13
    print("squared reflection at sqrt(3)",F(1,3969),F(1,4))
    # Agreement of degree <=10 polynomials at eleven distinct inputs is an identity.
    points = [F(i) for i in range(-5,6)] + [None,F(1,3),F(2,7)]
    for base in (0,1,3):
        for sign in (-1,1):
            points.append(F(base)+F(sign,2**44))
    points.extend([F(1,10**40),F(10**40)])
    worst = 0.0
    for x in points:
        expected = tuple(t.approximate() for t in exact(x))
        xx = math.inf if x is None else float(x)
        worst = max(worst,diff(expected,demo.passing(xx)))
        if x in NODES:
            assert diff(expected,demo.violating(xx)) < 2e-13
            print("node",x,"squared loaded reflection",Y[x][0].normsq())
    # At the additional twelfth root z=i the prescribed original S is diag(1/2,0).
    # All even twelfth roots are exactly the original six roots.
    probe = (K(F(1,2)),ZERO,ZERO)
    check_passive(probe,F(1),strict=True)
    assert change_forward(probe)==(K(F(1,2)),ZERO,-K(G))
    assert change_forward(probe)[0].normsq() > F(1,10)
    assert diff(demo.violating(math.sqrt(3)),(0.5,0,0)) < 2e-13
    assert worst<2e-13
    print("exact cardinal, norm, conjugation and mask checks passed")
    print("exact comparisons",len(points),"maximum absolute entry difference",worst)


def stress():
    # The proof in FIT.md supplies the continuum guarantees, independent of this grid.
    points = [j/512 for j in range(-4096,4097)]
    for v in (0.0,1.0,3.0,-1.0,-3.0):
        points.extend((math.nextafter(v,-math.inf),math.nextafter(v,math.inf)))
    points.extend((math.inf,-math.inf,1e305,-1e305,1e-305,-1e-305))
    worst = [0.0]*6
    for t in points:
        p = demo.passing(t)
        q = demo.violating(t)
        vals = (diff(p,demo.fourier(t,demo.SIX)),
                diff(p,tuple(v.conjugate() for v in demo.passing(-t))),
                diff(q,tuple(v.conjugate() for v in demo.violating(-t))),
                demo.norm2(p),demo.norm2(q),abs(demo.reflection(p))**2)
        assert all(math.isfinite(v) for v in vals)
        worst = [max(u,v) for u,v in zip(worst,vals,strict=True)]
    assert max(worst[:3])<2e-13
    assert max(worst[3:5])<=1+2e-13
    assert worst[5]<=0.1+2e-13
    print("floating grid size",len(points))
    print("max two-form discrepancy and each conjugation discrepancy",*worst[:3])
    print("max squared norms and first squared reflection",*worst[3:])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exact_checks()
    stress()
