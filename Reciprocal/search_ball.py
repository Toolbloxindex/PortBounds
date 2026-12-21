"""Competing opposite-witness searches for arrays of open, feasible points."""
import numpy as np
from reciprocal import nearest,average,transpose,norm,competitors,clip,scale
from returns import loaded
from ball import disk,PAD,LEVEL
from ball_witness import target
def outer(S,g,delta):
    X,d,k=nearest(S)
    fit=d<delta-PAD
    bad=d>delta+PAD
    A=average(S)
    R=np.maximum(0.,delta**2-abs((S[:,0,1]-S[:,1,0])*.5)**2)
    h=np.zeros(len(A),complex);r=np.zeros(len(A))
    if np.any(fit):
        h[fit],r[fit]=disk(A[fit],R[fit,None,None]*np.eye(2)[None],g)
    low=fit&(abs(h)+r<LEVEL-PAD)
    high=fit&(abs(h)-r>LEVEL+PAD)
    unknown=fit&~(low|high)
    val=abs(loaded(X,g))
    assert np.all(~low|(val<LEVEL)) and np.all(~high|(val>LEVEL))
    return dict(X=X,d=d,h=h,r=r,fit=fit,bad=bad,low=low,high=high,unknown=unknown,side=np.where(val<LEVEL,1.,-1.),margin=abs(val-LEVEL))
def prepare(S,g,delta,out):
    sel=out["unknown"]&(out["margin"]>PAD)
    return sel,(S[sel],g,delta[sel],out["X"][sel],out["side"][sel],out["h"][sel],out["r"][sel])
def verify(bundle,Y):
    S,g,D,X,side,h,r=bundle
    if not len(S):return np.array([],bool)
    good=(abs(loaded(Y,g))-LEVEL)*side>PAD
    # Fresh SVD and direct scalar calculation from the returned matrices.
    for M,t in [(Y,1),(X,-1)]:
        W=M[good];d=D[good]
        assert np.all(abs(W[:,0,1]-W[:,1,0])<1e-10)
        assert np.all(norm(W)<=1+1e-10)
        assert np.all(norm(W-S[good])<=d+1e-10)
        den=1.-g*W[:,1,1]
        z=(W[:,0,0]-g*np.linalg.det(W))/den
        assert np.all((abs(z)-LEVEL)*side[good]*t>PAD-1e-12)
    return good
def fastnorm(S):
    x=S[:,:,0];y=S[:,:,1]
    a=np.sum(abs(x)**2,axis=1);b=np.sum(abs(y)**2,axis=1)
    c=np.sum(x.conj()*y,axis=1)
    return np.sqrt((a+b+np.hypot(a-b,2*abs(c)))*.5)
def ordinary(bundle):
    S,g,D,X,side,h,r=bundle
    Z=X.copy()
    for M in competitors(S).values():
        ok=(fastnorm(M-S)<D)&((abs(loaded(M,g))-LEVEL)*side>PAD)
        Z[ok]=M[ok]
    return Z
def propose(bundle):
    S,g,D,X,side,h,r=bundle
    Z=X.copy()
    active=np.arange(len(S))
    for step in (0.,.02,.1,.25,.5,.8):
        if not len(active):break
        i=active
        room=r[i]+side[i]*(abs(h[i])-LEVEL)
        offset=np.full(len(i),1.e-7) if step==0 else np.maximum(2*PAD,step*room)
        phase=np.where(abs(h[i])>0,h[i]/np.maximum(abs(h[i]),1e-100),1.)
        w=phase*(LEVEL+side[i]*offset)
        ok,M,d,Y=target(S[i],w,g,D[i])
        ok&=(abs(loaded(M,g))-LEVEL)*side[i]>PAD
        Z[i[ok]]=M[ok]
        active=i[~ok]
    return Z
def pushback(M,X,S,D,iters):
    """Segment back from a contraction to the known feasible matrix, remaining contractive."""
    v=fastnorm(M-S)>D
    W=M.copy()
    if not np.any(v):return W
    T=X[v];R=M[v]-T
    l=np.zeros(len(T));h=np.ones(len(T))
    for _ in range(iters):
        q=(l+h)*.5
        ok=fastnorm(T+q[:,None,None]*R-S[v])<=D[v]
        l=np.where(ok,q,l);h=np.where(ok,h,q)
    W[v]=T+l[:,None,None]*R
    return W
def gradient(M,side,g):
    v=np.stack([np.ones(len(M)),g*M[:,0,1]/(1.-g*M[:,1,1])],axis=1).conj()
    phase=loaded(M,g)
    phase=phase/np.maximum(abs(phase),1e-100)
    u=side*phase/np.sum(abs(v)**2,axis=1)
    return u[:,None,None]*v[:,:,None]*v[:,None,:]
def projected(bundle,long=False):
    S,g,D,X,side,h,r=bundle
    A=average(S)
    Z=X.copy()
    active=np.arange(len(S))
    # A local radial ascent/descent followed by reciprocal clipping.
    for k in range(4 if long else 1):
        if not len(active):break
        i=active
        P=A[i] if k in (0,2) else X[i]
        step=(1.,2.,4.,.75)[k]
        T=P+(step*D[i])[:,None,None]*gradient(P,side[i],g)
        W=average(clip(T))
        M=pushback(W,X[i],S[i],D[i],12 if long else 9)
        ok=(abs(loaded(M,g))-LEVEL)*side[i]>PAD
        Z[i[ok]]=M[ok];i=i[~ok];W=W[~ok]
        if len(i):
            # Alternating projections onto the spectral error ball and reciprocal contractions.
            for j in range(14 if long else 2):
                U=S[i]+D[i,None,None]*clip((W-S[i])/D[i,None,None])
                W=average(clip(average(U)))
            M=pushback(W,X[i],S[i],D[i],16 if long else 10)
            valid=(abs(loaded(M,g))-LEVEL)*side[i]>PAD
            Z[i[valid]]=M[valid];i=i[~valid]
        active=i
    return Z
def longsearch(bundle):return projected(bundle,True)
def backwards(S,g,budget=.05):
    n=len(S)
    out=outer(S,g,np.full(n,budget))
    ok=out["unknown"]&(out["margin"]>PAD)
    row=np.flatnonzero(ok)
    if not len(row):return row,np.array([]),np.array([]),np.zeros((0,2,2),complex)
    T=S[row];A=average(T)
    skew=abs((T[:,0,1]-T[:,1,0])*.5)
    L=skew.copy();H=np.full(len(T),budget)
    def circle(delta):
        return disk(A,np.maximum(0,delta**2-skew**2)[:,None,None]*np.eye(2)[None],g)
    for _ in range(30):
        d=(L+H)*.5
        h,r=circle(d)
        able=abs(abs(h)-LEVEL)<=r
        H=np.where(able,d,H);L=np.where(able,L,d)
    h,r=circle(H)
    side=out["side"][row]
    w=np.where(abs(h)>0,h/np.maximum(abs(h),1e-100),1.)*(LEVEL+side*1e-6)
    d=out["d"][row];lower=np.maximum(d,L)-PAD
    lo=lower.copy();hi=np.full(len(T),.1)
    feasible,initial,_,_=target(T,w,g,hi)
    for _ in range(23):
        mid=(lo+hi)*.5
        flag,_,_,_=target(T,w,g,mid)
        hi=np.where(flag,mid,hi);lo=np.where(flag,lo,mid)
    flag,M,_,_=target(T,w,g,hi)
    assert np.array_equal(feasible,flag)
    upper=np.where(feasible,np.maximum(d,fastnorm(T-M))+PAD,np.inf)
    assert np.all(lower<=upper+1e-9)
    b=(T[flag],g,upper[flag],out["X"][row][flag],side[flag],h[flag],r[flag])
    assert np.all(verify(b,M[flag]))
    return row,lower,upper,M
if __name__=="__main__":
    assert __debug__
    rng=np.random.default_rng(413)
    S=rng.normal(size=(5000,2,2))+1j*rng.normal(size=(5000,2,2))
    S=average(clip(S))
    S[:,0,1]+=rng.uniform(0.,.01,len(S))
    for g in [-1/3,0.,1/3]:
        D=np.full(len(S),.05)
        O=outer(S,g,D)
        sel,b=prepare(S,g,D,O)
        print("open",g,sum(sel))
        for fun in [ordinary,projected,longsearch,propose]:
            M=fun(b)
            print(fun.__name__,sum(verify(b,M)))
        row,l,h,M=backwards(S,g)
        print("backward",len(row),sum(np.isfinite(h)))
    print("PASS")
