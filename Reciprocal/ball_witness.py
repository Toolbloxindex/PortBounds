"""Construct a symmetric perturbation for a target loaded response.
At a prescribed budget, a two-disk test often also supplies a passive witness.
"""
import numpy as np
from reciprocal import nearest,average,transpose,norm,competitors
from returns import loaded
from ball import adj,disk,PAD,LEVEL
def target(S,w,g,delta):
    A=average(S);n=len(A)
    skew=.5*(S[:,0,1]-S[:,1,0])
    if g!=0:
        B=-A.copy();B[:,0,0]+=w;B[:,1,1]+=1/g
        U,s,V=np.linalg.svd(B)
        v=V[:,1,:].conj()
        # Fix phase to make first coordinate real and positive.
        v=v*(v[:,0].conj()/abs(v[:,0]))[:,None]
        zeta=np.einsum("ni,nij,nj->n",v,B,v)
        assert np.min(abs(v[:,0]))>1e-6
        assert np.max(abs(abs(zeta)-s[:,1]))<1e-9
    else:
        v=np.tile([1.+0j,0.+0j],(n,1));zeta=w-A[:,0,0]
    W=np.stack([v[:,0],-v[:,1].conj(),v[:,1],v[:,0].conj()],axis=1).reshape(-1,2,2)
    C=transpose(W)@A@W
    C[:,0,0]+=zeta
    def lift(x):
        V=C.copy();V[:,1,1]+=x
        return W.conj()@V@adj(W)
    # Closest symmetric solution without imposing passivity.
    phase=np.where(abs(skew)>0,skew/np.where(abs(skew)==0,1,skew.conj()),1.)
    ideal=lift(zeta.conj()*phase)
    optimum=np.hypot(abs(skew),abs(zeta))
    assert np.max(abs(norm(ideal-S)-optimum))<1e-9
    assert np.max(abs(loaded(ideal,g)-w))<1e-9
    # Intersect completion disks in the remaining complex coordinate.
    dr=delta*delta-abs(zeta)**2
    dp=1-abs(C[:,0,0])**2
    valid=(dr>1e-15)&(dp>1e-15)
    dr=np.where(dr>1e-15,dr,1.);dp=np.where(dp>1e-15,dp,1.)
    c1=zeta.conj()*skew**2/dr
    r1=delta*(1-abs(skew)**2/dr)
    c2=-C[:,1,1]-C[:,0,0].conj()*C[:,0,1]**2/dp
    r2=1-abs(C[:,0,1])**2/dp
    valid&=(r1>1e-10)&(r2>1e-10)&(abs(c1-c2)<r1+r2-1e-10)
    rsum=np.where(valid,r1+r2,1.)
    x=np.where(valid,(c1*r2+c2*r1)/rsum,0.)
    X=lift(x)
    if np.any(valid):
        Y=X[valid]
        assert np.max(norm(Y))<=1+1e-10
        assert np.max(norm(Y-S[valid])-delta[valid])<1e-10
        assert np.max(abs(loaded(Y,g)-w[valid]))<1e-10
        assert np.max(abs(Y[:,0,1]-Y[:,1,0]))<1e-10
    return valid,X,optimum,ideal
def scan(S,g,delta):
    A=average(S)
    t=abs(S[:,0,1]-S[:,1,0])*.5
    R=delta**2-t**2
    h,r=disk(A,R[:,None,None]*np.eye(2)[None],g)
    assert np.min(R)>0 and np.min(abs(h))>1e-12
    direction=h/abs(h)
    # Check both radial directions on the exact disk.
    for sign in (-1,1):
        ep=h+sign*r*direction
        valid,X,d,Y=target(S,ep,g,delta)
        assert np.max(abs(d-delta))<1e-8
    Z,d,_=nearest(S)
    before=abs(loaded(Z,g))
    want=np.where(before<LEVEL,1.,-1.)
    def cross(M):
        return (abs(loaded(M,g))-LEVEL)*want>PAD
    simple=np.zeros(len(A),bool)
    alt=Z.copy()
    for X in competitors(S).values():
        v=(norm(X)<=1+1e-11)&(norm(X-S)<delta-PAD)&cross(X)
        alt[v]=X[v]
        simple|=v
    possible=(r+want*(abs(h)-LEVEL)>PAD)&(abs(before-LEVEL)>PAD)
    # Test small and larger radial excursions on the opposite side.
    found=np.zeros(len(A),bool)
    room=np.maximum(0,r+want*(abs(h)-LEVEL))
    for margin in [np.full(len(h),1e-7),.02*room,.1*room,.25*room,.5*room,.8*room]:
        w=direction*(LEVEL+want*margin)
        v,X,_,_=target(S,w,g,delta)
        v&=possible&cross(X)&(margin>PAD)
        alt[v]=X[v];found|=v
    simple&=abs(before-LEVEL)>PAD
    proved=simple|found
    assert np.all(~proved|possible)
    if np.any(proved):
        assert np.all(cross(alt)[proved])
        assert np.max(norm(alt[proved]))<=1+1e-10
        assert np.max(norm(alt[proved]-S[proved])-delta[proved])<1e-10
        assert np.max(norm(Z[proved]))<=1+1e-10
        assert np.max(norm(Z[proved]-S[proved])-delta[proved])<1e-10
    return proved,simple,found,Z,alt,h,r
