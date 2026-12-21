"""Pointwise 2-port return-loss classification for every spectrally nearest contraction.
Arrays contain a leading sample axis. No passivity or causality claim across frequencies.
"""
import numpy as np
E=3e-10
BAND=4e-12
def basis(S):
    U,s,V=np.linalg.svd(S)
    a,b=s.T
    P=U[:,:,0:1]@V[:,0:1,:]
    Q=U[:,:,1:2]@V[:,1:2,:]
    return a,b,P,Q
def criterion(P,Q,g,db):
    q=10.**(-db/10)
    if abs(g)>=1:raise ValueError("A strictly passive load is required")
    A=P[:,0,0]
    B=Q[:,0,0]-g*np.linalg.det(P+Q)
    C=1-g*P[:,1,1]
    D=-g*Q[:,1,1]
    k=abs(B)**2-q*abs(D)**2
    ell=A*B.conj()-q*C*D.conj()
    def F(z):return abs(A+B*z)**2-q*abs(C+D*z)**2
    return k,ell,F
def extrema(a,b,P,Q,g,db=10):
    """For a>1, return exact candidate witnesses with numerical guard bands."""
    if not np.all(a>1):raise ValueError("Input must already be filtered to nonpassive samples")
    d=a-1
    k,ell,F=criterion(P,Q,g,db)
    origin=np.zeros_like(a);unit=origin+1
    def inboth(z):return (abs(z)<=1+BAND)&(abs(z-b)<=d+BAND)
    inner=-ell/np.where(k!=0,k,1)
    allz=[b/a,np.minimum(1,b),np.maximum(-1,b-d),np.minimum(1,b+d)]
    for j in [1,-1]:
        # Solve x^2+y^2=1, (x-b)^2+y^2=d^2. Endpoints suffice for tangent circles.
        x=(1+(b-d)*(b+d))/(2*np.where(b==0,1,b))
        x=np.clip(x,-1,1)
        allz.append(x+1j*j*np.sqrt(np.maximum(0,(1-x)*(1+x))))
    relaxing=[]
    for c,r in [(origin,unit),(b,d)]:
        slope=ell+k*c
        denom=abs(slope)
        u=np.where(denom>0,slope/np.where(denom>0,denom,1),1)
        points=[c+r*u,c-r*u,np.where((k!=0)&(abs(inner-c)<=r+BAND),inner,c)]
        allz.extend(points)
        v=F(np.asarray(points))
        relaxing.append((np.min(v,axis=0)>E)|(np.max(v,axis=0)<-E))
    z=np.asarray(allz)
    good=inboth(z)
    assert np.all(good[:2])
    h=F(z)
    m=np.where(good,h,np.inf);M=np.where(good,h,-np.inf)
    lo=np.min(m,axis=0);hi=np.max(M,axis=0)
    zlo=np.take_along_axis(z,np.argmin(m,axis=0)[None,:],axis=0)[0]
    zhi=np.take_along_axis(z,np.argmax(M,axis=0)[None,:],axis=0)[0]
    def mixed(p):return (np.min(m[:p],axis=0)<-E)&(np.max(M[:p],axis=0)>E)
    cls=np.select([hi< -E,lo>E,(lo< -E)&(hi>E)],[1,-1,0],default=9)
    assert np.all((cls==0)|~mixed(6))
    relax=relaxing[0]|relaxing[1]
    assert not np.any((cls==0)&relax)
    return dict(cls=cls,zlo=zlo,zhi=zhi,low=lo,high=hi,conventional=mixed(2),axis=mixed(4),corners=mixed(6),relaxed=relax)
def loaded(X,g):
    return X[:,0,0]+g*X[:,0,1]*X[:,1,0]/(1-g*X[:,1,1])
def check(S,A,C,g,db=10):
    """Validate the actual output matrices with direct 2-port arithmetic."""
    a,b,P,Q=A
    obs=[]
    for mode,Z in (("low",C["zlo"]),("high",C["zhi"])):
        X=P+Z[:,None,None]*Q
        norm=lambda M:np.linalg.svd(M,compute_uv=False)[:,0]
        assert np.all(norm(X)<=1+2e-10)
        assert np.all(abs(norm(X-S)-(a-1))<2e-10)
        D=abs(1-g*X[:,1,1])**2
        h=(abs(loaded(X,g))**2-10.**(-db/10))*D
        assert np.allclose(h,C[mode],atol=2e-11,rtol=2e-11)
        obs.append(h)
    lo,hi=obs
    assert np.all(lo<=hi+2e-10)
    assert np.all(hi[C["cls"]==1]<0) and np.all(lo[C["cls"]==-1]>0)
    assert np.all(hi[C["cls"]==0]>0) and np.all(lo[C["cls"]==0]<0)
def classify(S,g,db=10):
    S=np.asarray(S,complex)
    if S.shape!=(2,2) or not np.isfinite(S).all():raise ValueError("Provide one finite 2x2 array.")
    if abs(g)>=1:raise ValueError("A strictly passive load is required")
    A=basis(S[None,:,:])
    a,b,P,Q=A
    if a[0]<=1:
        v=abs(loaded(S[None,:,:],g)[0])
        return ("clears" if v<=10**(-db/20) else "falls short"),S,S
    C=extrema(*A,g,db);check(S[None,:,:],A,C,g,db)
    label={1:"clears",-1:"falls short",0:"depends on choice",9:"near boundary"}[int(C["cls"][0])]
    return label,P[0]+C["zlo"][0]*Q[0],P[0]+C["zhi"][0]*Q[0]

