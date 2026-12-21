"""Independent exact and numerical checks of the passband examples."""
from fractions import Fraction as F
import math
import interpolate as ex

A = 3
INF = math.inf
NODES = (INF, 0, A, -A)
B_AT_NODE = (1, -1, -1j, 1j)
Y_OFF = (0.75, 0.0, -ex.G)
Y = (ex.SIX[0], (0.25, 0.5, -ex.G), Y_OFF, Y_OFF)


def localized(x, eta):
    """Stable four-node evaluation, valid for 0<eta<=1/4."""
    if not 0 < eta <= 0.25 or math.isnan(x):
        raise ValueError("Check frequency and positive scale")
    if math.isinf(x):
        x = INF
    if x in NODES:
        return ex.to_original(Y[NODES.index(x)])
    # Preserve the small difference x-A. Scale before squaring.
    r = max(A,abs(x))
    phase1 = complex(x/r, A/r)
    phase2 = complex(((x-A)/r)*((x+A)/r), (2*eta/r)*(x/r))
    B = (phase1/phase1.conjugate())*(phase2/phase2.conjugate())
    p,q,u = abs(x),abs(x-A),abs(x+A)
    m = min(1.,p,q,u)
    weights = [m*m,(A*(m/p))**2,2*(eta*(m/q))**2,2*(eta*(m/u))**2]
    total = math.fsum(weights)
    coeff = [B*(num/total)/p for num,p in zip(weights,B_AT_NODE,strict=True)]
    return ex.to_original(ex.combine(Y,coeff))


def exact_response(x, eta):
    """Direct rational expression for the loaded scalar response, no root search."""
    x = F(x)
    eta = F(eta)
    h = x*x-A*A
    # H=(x-iA)*(h-2i*eta*x)
    u,v = x*h-2*A*eta*x, -2*eta*x*x-A*h
    d1,d2 = u*u-v*v, 2*u*v
    p,q = -A*A*h*h/4, 6*A*eta*eta*x**3
    denominator = d1*d1+d2*d2
    assert denominator == ((x*x+A*A)*(h*h+4*eta*eta*x*x))**2
    return (p*d1+q*d2)/denominator, (q*d1-p*d2)/denominator


def magnitude2(t):
    return sum(v*v for v in t)


def grid(eta):
    values = {0.,1.,3.,math.nextafter(3.,0.),math.nextafter(3.,math.inf)}
    for t in (1,2,3,4,0.5,2**-10,2**-20,2**-36):
        for sign in (-1,1):
            values.add(3+sign*t*eta)
            values.add(sign*t*eta)
    return sorted(values | {-x for x in values})


def check_localized():
    for eta in (2**-2,2**-8,2**-24):
        worst = 0.0
        # F(float) represents the actual binary test inputs exactly.
        for x in grid(eta):
            a,b = exact_response(x,eta)
            model = localized(x,eta)
            worst = max(worst, abs(complex(float(a),float(b))-ex.reflection(model)))
            assert ex.norm2(model) <= 1+2e-13
            if abs(x)<=1:
                assert a*a+b*b<=F(1,16)
        assert worst < 2e-13
        assert exact_response(F(0),F(eta))==(F(1,4),F(0))
        assert exact_response(F(3),F(eta))==(F(3,4),F(0))
        assert magnitude2(exact_response(A+eta,eta)) > F(1,10)
        assert magnitude2(exact_response(A+2*eta,eta)) < F(1,10)
        print("eta",eta,"exact comparisons",len(grid(eta)),
              "max complex reflection discrepancy",worst,
              "normalized modal time 1/eta",1/eta)


def check_bands():
    # The proof in EXAMPLES.md gives a continuum bound for the twelve-node fit.
    assert F(2,7)+(F(1,2)-F(2,7))*F(1,8) == F(5,16)
    assert F(5,16)**2 < F(1,10)
    for model,limit in ((ex.violating,5/16), (lambda x:localized(x,0.25),1/4)):
        points = [j/2048 for j in range(2049)]
        if model is ex.violating:
            points += [3*2048/j for j in range(2048,0,-1)]
        points += [-x for x in points]
        maximum = max(abs(ex.reflection(model(x))) for x in points)
        assert maximum <= limit+2e-13
        print("sampled passband points",len(points),"maximum magnitude",maximum,
              "proved upper bound",limit)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_localized()
    check_bands()
