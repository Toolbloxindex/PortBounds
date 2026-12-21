"""Conditional pointwise 10 dB certificate for a stated spectral uncertainty budget.
The scanner is intentionally conservative. See BALL.md and PLAN_BALL.md.
"""
import numpy as np
from reciprocal import nearest,average,transpose,norm,competitors
from returns import loaded
PAD=1e-8
LEVEL=np.sqrt(.1)
WEIGHTS=(.0005,.001,.002,.003,.005,.01,.015,.02,.025,.03,.04,.05,.1,.2,.4)
def adj(A):return transpose(A.conj())
def disk(M,R,g):
    """Image of (X-M)*(X-M) <= R in the scalar terminated reflection plane."""
    a,b,c,d=M[:,0,0],M[:,0,1],M[:,1,0],M[:,1,1]
    H=1-g*d
    h=abs(H)**2-abs(g)**2*R[:,1,1].real
    assert np.min(h)>.02
    B=g*b
    v=H.conj()*c+np.conj(g)*R[:,1,0]
    q=R[:,0,0].real-abs(c)**2+abs(v)**2/h
    assert np.min(q)>-1e-12
    return a+B*v/h,np.sqrt(np.maximum(0,q)*(1+abs(B)**2/h))
def intersects(disks):
    """Numerical outer check for a common point on the threshold circle.
    Intersect angular arcs by checking every transition and angle zero.
    """
    centers=np.asarray([h for h,r in disks]).T
    radii=np.asarray([r for h,r in disks]).T+PAD
    den=2*LEVEL*abs(centers)
    t=(LEVEL**2+abs(centers)**2-radii**2)/np.where(den>0,den,1.)
    a=np.angle(centers);phi=np.arccos(np.clip(t,-1,1))
    candidates=np.concatenate([a+phi,a-phi,np.zeros((len(a),1))],axis=1)
    w=LEVEL*np.exp(1j*candidates)
    hits=np.ones_like(w,bool)
    for i in range(len(disks)):
        hits&=abs(w-centers[:,i,None])<=radii[:,i,None]+1.e-11
    return np.any(hits,axis=1)
def cap(A,r,g,disk0):
    """Enclose |Gamma| under a symmetric ball and passivity by a directional bound."""
    n=len(r)
    p=loaded(A,g)
    base=abs(p)
    direction=np.where(base>0,p/np.where(base>0,base,1.),1.)
    u=1-g*A[:,1,1]
    beta=g*A[:,0,1]/u
    v=np.stack([np.ones(n),beta],axis=1).conj()
    F=direction[:,None,None]*v[:,:,None]*v[:,None,:]
    length=1+abs(beta)**2
    U,s,V=np.linalg.svd(A)
    H=U[:,:,0:1]@V[:,0:1,:]
    dot=np.einsum("ijk,ijk->i",F.conj(),H)
    wedge=abs(F[:,0,0]*H[:,1,1]+F[:,1,1]*H[:,0,0]-F[:,1,0]*H[:,0,1]-F[:,0,1]*H[:,1,0])
    ph=np.exp(1j*np.deg2rad(np.arange(-12,12.01,.5)))[:,None]
    offset=ph.real*s[:,0]-1.
    assert np.max(offset-r)<1e-10
    def support(sign):
        c=sign*(ph*dot).real-wedge
        c=np.clip(c,-length,length)
        active=(offset>-r)&(r*c+offset*length>0)
        prod=np.maximum(0,(r-offset)*(r+offset)*(length-c)*(length+c))
        value=np.where(active,np.sqrt(prod)-c*offset,r*length)
        return np.min(value,axis=0)
    den=abs(u)-abs(g)*r
    assert np.min(den)>.1
    rem=abs(g)*r*r*length/den
    lo=np.maximum(0,base-support(-1.)-rem)
    disp=abs(disk0[0]-p)+disk0[1]
    hi2=base**2+2*base*(support(1.)+rem)+disp**2
    assert np.min(hi2)>-1e-10
    return lo,np.sqrt(np.maximum(0,hi2))
def screen(S,delta,g,stress=False):
    """Input shape (n,2,2), real-valued nonnegative delta vector, one fixed load."""
    X,d,k=nearest(S)
    fit=d<delta-PAD
    idx=np.flatnonzero(fit)
    c=dict(incompatible=d>delta+PAD,near=abs(d-delta)<=PAD,feasible=fit)
    extra={}
    if not len(idx):return c,extra
    Z=S[idx];X=X[idx];D=delta[idx]
    A=average(Z)
    rad=np.sqrt(np.maximum(0,D*D-abs(Z[:,0,1]-Z[:,1,0])**2*.25))
    L=lambda t:t[:,None,None]*np.eye(2)[None,:,:]
    disks=[disk(Z,L(D**2),g)]
    certified=[~intersects(disks)]
    disks.append(disk(A,L(rad**2),g))
    certified.append(~intersects(disks))
    nominal=disks[-1]
    G=adj(A)@A
    for t in WEIGHTS:
        R=L((1-t)*rad**2+t)-t*(1-t)*G
        disks.append(disk((1-t)*A,R,g))
    certified.append(~intersects(disks))
    lo,hi=cap(A,rad,g,nominal)
    certified.append((lo>LEVEL+PAD)|(hi<LEVEL-PAD))
    raw=abs(loaded(Z,g))
    y=abs(loaded(X,g));low=y<LEVEL
    # Validation against direct feasible choices and every enclosing bound.
    def check(W,ok):
        if not np.any(ok):return
        w=loaded(W,g)
        assert np.all((abs(w)[ok]>=lo[ok]-1e-9)&(abs(w)[ok]<=hi[ok]+1e-9))
        for center,r in disks:
            assert np.all(abs(w-center)[ok]<=r[ok]+1e-9)
        assert np.all(~(ok&(certified[2]|certified[3])&((abs(w)<LEVEL)!=low)))
    check(X,np.ones(len(X),bool))
    for W in competitors(Z).values():
        ok=(norm(W)<=1+1e-11)&(norm(W-Z)<=D)
        check(W,ok)
    if stress:
        # Seeded alternatives along lines to unconstrained contractions.
        rng=np.random.default_rng(42)
        for _ in range(10):
            U=rng.normal(size=Z.shape)+1j*rng.normal(size=Z.shape)
            W=average(U);W=W/np.maximum(1.,norm(W))[:,None,None]
            m=np.minimum(1.,(D-d[idx])/np.maximum(1e-9,norm(W-X)))
            W=X+m[:,None,None]*(W-X)
            check(W,np.ones(len(W),bool))
    assert np.all(~certified[0]|certified[1]) and np.all(~certified[1]|certified[2])
    def remap(B):
        tmp=np.zeros(len(S),bool);tmp[idx]=B;return tmp
    extra.update(index=idx,center=raw,reciprocal=y,lo=lo,hi=hi,delta=D,dist=d[idx],disk_center=abs(nominal[0]),disk_radius=nominal[1])
    direct,rec,passive,half=certified
    final=passive|half
    for name,B in dict(unrestricted=direct,reciprocity=rec,passive=passive,half=half,
                       gain=half&~passive,all_clear=final&low,all_fail=final&~low,final=final,
                       reversal=final&((raw<LEVEL)!=low),unresolved=~final).items():c[name]=remap(B)
    return c,extra
