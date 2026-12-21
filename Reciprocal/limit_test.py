"""Boundary, limit and adverse numerical tests for complex two-port contractions."""
import numpy as np
import returns as rv
from reciprocal import nearest,norm,transpose
from decimal_projection import nearest_decimal
def diameter(a,b):
    if b<0 or a<b or not np.isfinite(a+b):raise ValueError("use finite ordered singular values")
    if a<=1 or a==b:return 0.
    d=a-1
    if b==0:return 2*min(1.,d)
    if np.hypot(b,d)<=1:return 2*d
    if np.hypot(b,1.)<=d:return 2.
    # Heron's product for circle intersections, (d+1)-b is a-b.
    return np.sqrt((a+b)*(a-b)*(b+1-d)*(b+d-1))/b
def coefficient(a,b,f):
    """For a>b>=0, a>1, unitary-congruence diagonal coordinates.
    f is any nonzero complex skew direction there, normalized here.
    """
    if not (a>b>=0 and a>1 and np.isfinite(a+b)):raise ValueError("use a>b>=0 and a>1")
    f=np.asarray(f,complex)
    if np.any(abs(f)==0) or not np.isfinite(f).all():raise ValueError("finite nonzero phases required")
    f=f/abs(f)
    d=a-1
    q=2*f.imag*(f.imag-1j*f.real)  # 1−f² without loss of small angular increments
    z=(b-d)+d*q
    u=((b-a)+a*q)/((a-b)+b*q)
    return np.where(abs(z)<=1.,z,u)
def tests():
    rng=np.random.default_rng(20261222)
    J=np.array([[0,1],[-1,0]],complex)
    f=np.exp(2j*np.pi*np.arange(2048)/2048)
    base=[(1.1,.45),(1.2,.95),(1.07,0.),(2.4,0.),(2.45,.12),(2.,1.4),(1.2,1.1),(1.3,1.299),(1.4,.6),(1.8,1.6),(2.,.95)]
    trials=0;worst=0.;ambient=0.;grid=0.
    for a,b in base:
        u=coefficient(a,b,f)
        d=a-1
        assert np.all(abs(u)<=1+1e-11) and np.all(abs(u-b)<=d+1e-11)
        assert np.all(np.minimum(abs(abs(u)-1),abs(abs(u-b)-d))<1e-11)
        grid=max(grid,diameter(a,b)-2*np.max(abs(u.imag)))
        assert 2*np.max(abs(u.imag))<=diameter(a,b)+1e-10
        S=np.diag([a,b])[None]+1.e-7*f[:,None,None]*J
        X,dist,k=nearest(S)
        expect=np.zeros_like(X);expect[:,0,0]=1;expect[:,1,1]=u
        err=norm(X-expect)
        worst=max(worst,max(err))
        assert np.max(err)<2e-6
        # Perturb in an unrelated unitary congruence, hence det(U)*f in lab coordinates.
        T=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        skew=np.linalg.det(T)*f
        W=(T@np.diag([a,b])@T.T)[None,:,:]+1.e-7*skew[:,None,None]*J
        Y,_,_=nearest(W)
        ambient=max(ambient,np.max(norm(Y-T@expect@T.T)))
        trials+=len(u)
    print("directions",trials,"largest error in diagonal and mixed coordinates",worst,ambient,"diameter sampling shortfall",grid)
    assert ambient<2e-5
    # Near repeated singular values. A direct perturbation-independent upper bound
    # on movement from the polar factor is sqrt((a−b)(a+b−2)/b) for b>=1.
    N=64
    def unit():return np.linalg.qr(rng.normal(size=(N,2,2))+1j*rng.normal(size=(N,2,2)))[0]
    U,V=unit(),unit()
    for gap in [0.,1e-15,1e-12,1e-9,1e-5]:
        sv=np.array([1.37,1.37-gap])
        S=U@(sv[:,None]*V)
        A=rv.basis(S);a,b,P,Q=A
        C=rv.extrema(*A,-1/3,10.)
        rv.check(S,A,C,-1/3,10.)
        fbound=np.sqrt(np.maximum(0,(a-b)*(a+b-2)/b))
        sep=max(np.max(abs(C[z]-1))for z in ("zlo","zhi"))
        assert sep<=np.max(fbound)+1e-7
        W=U@(sv[:,None]*transpose(U))
        H,dist,k=nearest(W)
        assert np.max(abs(dist-.37))<1e-10
        assert np.max(norm(H-U@transpose(U)))<=np.max(fbound)+1e-7
        print("gap",gap,"lens floating displacement",sep,"theoretical radius",np.sqrt(gap*(2*1.37-gap-2)/(1.37-gap)))
    # Floating-point agreement with a separate Decimal implementation.
    cases=rng.normal(size=(96,2,2))+1j*rng.normal(size=(96,2,2))
    X,dist,k=nearest(cases)
    err=0.;gap=0.
    for i,S in enumerate(cases):
        z=[[(str(w.real),str(w.imag)) for w in row] for row in S]
        H,D,K=nearest_decimal(z)
        G=np.array([[complex(float(q),float(p))for q,p in row] for row in H])
        err=max(err,float(norm(X[i]-G)))
        gap=max(gap,abs(float(D)-dist[i]))
    assert max(gap,err)<1e-10
    print("decimal comparison",len(cases),"matrix",err,"distance",gap)
    print("PASS")
if __name__=="__main__":
    assert __debug__
    tests()
