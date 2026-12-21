"""Exact pointwise examples for RF_FEEDBACK.md. Standard library only."""
from fractions import Fraction as F

def check_symmetric_real(a, b, d, radius):
    # For a real symmetric 2x2 matrix, both radius*I ± X are PSD.
    assert radius >= 0
    for sign in (-1, 1):
        p, q = radius + sign*a, radius + sign*d
        assert p >= 0 and q >= 0 and p*q >= b*b

def weighted():
    a, b, d = F("0.3163"), F("0.9986"), F("-0.313")
    delta, q, threshold2 = F("0.05"), F("0.9486"), F("0.1")
    assert a*a > threshold2 and a*a + q*q < 1 and (b-q)**2 == delta**2
    # A true simultaneous witness: X=S/(1+delta), tested in both balls.
    l = 1/(1+delta)
    check_symmetric_real(a*l, b*l, d*l, 1)
    check_symmetric_real(a*(l-1), b*(l-1), d*(l-1), delta)
    assert (a*l)**2 < threshold2
    # Common W = [[1,k],[k,m]], split into (1-t)W and tW.
    # Eliminate w, then z from tr(W (X-tS)^* (X-tS)).
    t, k, m = F("0.95"), F("0.15"), F("0.05")
    assert 0 < t < 1 and m > k*k
    chi = 1 - k*k/(1+m-k*k/m)
    trace = (1+m)*(1-t + t*delta**2) - t*(1-t)*(
        a*a + b*b + 2*k*b*(a+d) + m*(b*b+d*d))
    assert chi > 0 and trace >= 0
    center, radius2 = t*a, trace/chi
    bound = F("0.315826")
    assert 0 < center < bound and (bound-center)**2 > radius2 and bound**2 < threshold2
    print("first-column norm squared",a*a+q*q,"first-entry squared",a*a)
    print("chi",chi,"disk center",center,"squared radius",radius2,"bound",bound)
    print("weighted certificate PASS")

def pole():
    # Two passive feasible conjugate endpoints and their infeasible image midpoint.
    g, delta = F("0.8"), F("0.5")
    a,b = F("0.7"),F("0.4")
    assert a*a+b*b <= 1 and (1-a)**2+b*b <= delta**2
    assert (1-g)**2 < (g*delta)**2
    mid = (a-g*(a*a+b*b))/((1-g*a)**2 + (g*b)**2)
    x = mid/(1+g*mid)
    assert mid==F(45,74) and x==F(9,22) and 1-x>delta
    print("outside convexity regime",mid,x,"PASS")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    weighted()
    pole()
