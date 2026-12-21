"""Two deliberately adverse exact examples, using only rational arithmetic."""
from fractions import Fraction as F

g = F(1,3)
d = F(1,20)
tau2 = F(1,10)


def response(x):
    a,b,h = x
    return a+g*b*b/(1-g*h)


def norm_at_most(x, r):
    # A real symmetric matrix has norm <=r iff rI+X and rI-X are PSD.
    a,b,h = x
    return r>=0 and all(r+u*a>=0 and r+u*h>=0 and
                        (r+u*a)*(r+u*h)>=b*b for u in (-1,1))


def reflection_matrix(t):
    p,q = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    assert p*p+q*q==1
    return p,q,-p


def scale(x, t):
    return tuple(v*t for v in x)


def difference(x, y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def eligible(x, s):
    return norm_at_most(x,1) and norm_at_most(difference(x,s),d)


def raw_pass_obstruction():
    c = reflection_matrix(F(393,200))
    e = F("0.049999")
    s = scale(c,1+e)
    assert e < d and eligible(c,s)
    assert response(s)**2<tau2 and response(c)**2>tau2
    # Completing the matrix square gives
    #   (1+e)||X-C||² <= d²-e²
    # whenever ||X||<=1 and ||X-(1+e)C||<=d, with C unitary.
    # The loaded map on contractions is 1/(1-|g|)^2 Lipschitz.
    room2 = (d*d-e*e)/(1+e)/(1-abs(g))**4
    bound = F("0.3163")
    assert response(c) < -bound and bound**2>tau2
    assert (response(c)+bound)**2>room2
    print("raw passes, fit impossible", tuple(str(v) for v in s))
    print("squared reflection of source and feasible contraction",
          float(response(s)**2), float(response(c)**2))
    print("fit must have magnitude above", bound)


def parameters():
    # A reciprocal orthogonal matrix C immediately inside the mask.
    lo, hi = 1_000_000, 2_000_000
    while hi-lo>1:
        m = (lo+hi)//2
        y = response(reflection_matrix(F(m,1_000_000)))
        if y>0 and y*y>tau2:
            lo=m
        else:
            hi=m
    t = F(hi,1_000_000)
    c = reflection_matrix(t)
    y = response(c)
    z = c[1]/(1-g*c[2])
    b = g*z
    assert y*y<tau2
    # w=(-b,1) is orthogonal to the loaded incident vector (1,b).
    # D is a real symmetric orthogonal matrix.
    # The off-direction change leaves that incident wave unchanged.
    shift = F("0.006")
    D = F("0.6"),F("0.8"),F("-0.6")
    w = b*b,-b,F(1)
    s = tuple(a+d*j+shift*v for a,j,v in zip(c,D,w,strict=True))
    a,l,h = s
    e1,e2 = y-a-l*b, z-l-h*b
    assert e1*e1+e2*e2==d*d*(1+b*b)
    assert y*y+z*z==1+b*b
    # Cancel the derivative in z of the (1,1) weighted matrix entry.
    lam = -(-g*l*e1+(1-g*h)*e2-d*d*g*b)/((1-g*g)*z)
    assert lam>0 and abs(1-g*h)>d*abs(g)
    return t,c,s,y,z,D,lam


def columns(Y, S):
    # For real Y=(y,z,u), outgoing columns of Y and incoming columns of I+GY.
    # The returned tuples are indexed first by column, then by row.
    y,z,u = Y
    a,l,h = S
    b = (y,z),(z,u)
    v = (F(1),g*z),(F(0),1+g*u)
    e = tuple((f-a*r-l*s,p-l*r-h*s) for (f,p),(r,s) in zip(b,v,strict=True))
    return b,v,e


def form(cols, k, m):
    # W=[[1,k],[k,m]]. Return tr(W C* C) for real C.
    x,y = cols
    return sum(a*a+2*k*a*b+m*b*b for a,b in zip(x,y,strict=True))


def trace_test(S,lam,k,m,cut):
    assert m>k*k and lam>0
    a,l,h = S
    # Convexity of both original transformed inequalities follows from
    # 1-|g|²>0 and |1-g*S22|²-d²|g|²>=0.
    assert 1-g*g>0 and (1-g*h)**2>d*d*g*g
    def objective(y,z,u):
        B,V,E = columns((y,z,u),S)
        return lam*form(B,k,m)+form(E,k,m)-(lam+d*d)*form(V,k,m)
    # PSD weights are lam*W and W. Real data make the imaginary part add a
    # nonnegative homogeneous quadratic. The real part is enough for exclusion.
    O = F(0)
    f = lambda z,u: objective(cut,z,u)
    base = f(O,O)
    A = (f(1,0)+f(-1,0))/2-base
    C = (f(0,1)+f(0,-1))/2-base
    B = (f(1,1)-f(1,0)-f(0,1)+base)/2
    p = (f(1,0)-f(-1,0))/4
    q = (f(0,1)-f(0,-1))/4
    det = A*C-B*B
    assert A>0 and C>0 and det>0
    z,u = (B*q-C*p)/det, (B*p-A*q)/det
    assert f(z+1,u)==f(z-1,u) and f(z,u+1)==f(z,u-1)
    value = f(z,u)
    slope = (objective(cut+1,z,u)-objective(cut-1,z,u))/2
    assert all(isinstance(v,F) for v in (value,slope,z,u))
    return value,slope


def simultaneous_obstruction():
    t,c,s,y,z,D,lam = parameters()
    # Full feasibility without the mask is essential.
    candidate = scale(s,1/(1+d))
    assert eligible(candidate,s)
    assert response(candidate)**2>tau2
    # Two distinct incomplete checks accept the very same loaded wave.
    error_only = difference(s,scale(D,d))
    assert norm_at_most(c,1) and not eligible(c,s)
    assert norm_at_most(difference(error_only,s),d)
    assert not eligible(error_only,s)
    assert response(error_only)==response(c)==y and y*y<tau2
    assert error_only[1]/(1-g*error_only[2])==z
    # One rational weighted matrix trace suffices for the joint obstruction.
    k,m,cut = F("0.003"), F("0.00005"), F("0.316229")
    value,slope = trace_test(s,lam,k,m,cut)
    print("joint counterexample t",t)
    print("source matrix S11 S12=S21 S22",tuple(str(v) for v in s))
    print("lambda k m cut",lam,k,m,cut)
    print("separate-control and eligible magnitudes",float(y),float(response(candidate)))
    print("weighted objective at support",float(value),"slope",float(slope))
    assert value>0 and slope<0 and cut>0 and cut*cut>tau2
    print("joint exclusion PASS")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw_pass_obstruction()
    simultaneous_obstruction()
