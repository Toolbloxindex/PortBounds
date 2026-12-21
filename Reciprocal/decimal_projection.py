"""Standard-library decimal implementation of RECIPROCAL.md, for one 2x2 sample.
Each complex entry is a pair of finite decimal strings, integers or Decimal numbers.
In particular, enter measurement text before conversion to binary floating point.
"""
from decimal import Decimal as D, localcontext
def pair(z):
    if len(z)!=2:raise ValueError("use real, imaginary pairs")
    if any(isinstance(v,float) for v in z):raise TypeError("supply decimal strings or Decimal numbers")
    t=tuple(D(v) for v in z)
    if not all(v.is_finite()for v in t):raise ValueError("finite data required")
    return t
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(v,k):return tuple(x*k for x in v)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def length(v):return dot(v,v).sqrt()
def conj(a):return a[0],-a[1]
def flip(z):return -z[1],z[0]
def kernel(z):
    (a,b),(c,d)=z
    skew=scale(sub(b,c),D(".5"))
    t=length(skew)
    phase=scale(skew,1/t) if t else (D(1),D(0))
    q=[scale(mul(x,conj(phase)),D(".5")) for x in (add(a,d),flip(sub(d,a)),flip(scale(add(b,c),-1)))]
    p,r=map(tuple,zip(*q))
    R=length(r);pn=length(p)
    e=scale(r,1/R) if R else scale(p,1/pn) if pn else (D(1),D(0),D(0))
    h=dot(e,p);w=sub(p,scale(e,h))
    Q=length(w);rho=length((h,Q+R));m=length((Q,t));H=length((h,R+m))
    v=max(D(0),(1-R)*(1+R)).sqrt()
    if rho<=1:
        x,y,distance,case=p,r,t,1
    elif (Q+R)>=R*rho:
        x=scale(e,h/rho)
        if Q:x=add(x,scale(w,((Q+R)/rho-R)/Q))
        y,distance,case=r,length((rho-1,t)),2
    elif R<1 and R*(abs(h)-v)<=v*m:
        x,y=scale(e,v if h>=0 else -v),r
        distance,case=length((abs(h)-v,Q,t)),3
    else:
        x,y=scale(e,h/H),scale(e,(R+m)/H)
        distance,case=H-1,4
    u,vv,ww=zip(x,y)
    a,d,b=[mul(phase,s)for s in (add(u,flip(vv)),sub(u,flip(vv)),flip(ww))]
    return ((a,b),(b,d)),distance,case
def nearest_decimal(S,precision=50):
    """Output matrix of real/imaginary Decimal pairs, distance, branch.
    Recompute twice with guard digits and compare. This is not interval arithmetic.
    A symmetric input can have several optima. The branch may vary on ties.
    """
    if not 16<=precision<=1000:raise ValueError("use 16 to 1000 digits")
    if len(S)!=2 or any(len(row)!=2 for row in S):raise ValueError("provide a 2x2 matrix")
    z=tuple(tuple(pair(v) for v in row) for row in S)
    numbers=[v for row in z for a in row for v in a if v!=0]
    span=max([v.adjusted() for v in numbers]+[0])-min([v.as_tuple().exponent for v in numbers]+[0])+1
    if span>5000:raise ValueError("decimal scale range too large")
    with localcontext() as ctx:
        ctx.prec=precision*2+span+24
        x1,d1,k1=kernel(z)
        ctx.prec=2*ctx.prec
        x,d,k=kernel(z)
        err=max([abs(d-d1)]+[length(sub(x[i][j],x1[i][j])) for i,j in [(0,0),(0,1),(1,1)]])
        if err>max(1,d)*D(10)**(-precision):raise ArithmeticError("inconsistent precisions")
        ctx.prec=precision
        return tuple(tuple(tuple(+v for v in p)for p in row)for row in x),+d,k
def _demo():
    with localcontext() as ctx:
        ctx.prec=140
        t=D("1e-40");a,b=D("-.325"),D("-.775")
        S=[[(a,0),(b+t,0)],[(b-t,0),(a,0)]]
        T=[[(a,0),(b,-t)],[(b,t),(a,0)]]
        X,dx,_=nearest_decimal(S,102);Y,dy,_=nearest_decimal(T,102)
        assert abs(X[0][0][0]+D(".225"))<D("1e-99") and abs(Y[0][0][0]+D(".325"))<D("1e-99")
        assert abs(dx-dy)<D("1e-100") and abs(dx-(D(".01")+t*t).sqrt())<D("1e-100")
        print("skew size",t,"minimum distance",dx)
        print("matched squared reflections",dot(X[0][0],X[0][0]),dot(Y[0][0],Y[0][0]))
        V=[[(D(".9"),D(".6")),(D(".1"),0)],[(D("-.1"),0),(D(".9"),D(".6"))]]
        Z,d,k=nearest_decimal(V,102)
        assert k==3 and abs(d*d-D(".02"))<D("1e-100")
        print("case 3 distance",d)
        # Exact branch-4 path. S0=diag(2,1.4) and f=i, u=-1.
        W=[[(2,0),(0,t)],[(0,-t),(D("1.4"),0)]]
        Wp,dk,k=nearest_decimal(W,102)
        assert k==4 and abs(Wp[1][1][0]-1)<D("1e-70")
        print("case 4 distance",dk)
        print("PASS")
if __name__=="__main__":
    assert __debug__
    _demo()
