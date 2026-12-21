"""Pointwise nearest symmetric 2x2 contraction for the operator norm.
See RECIPROCAL.md for the real-coordinate reduction and dual certificates.
"""
import numpy as np
def norm(A):
    return np.linalg.svd(A,compute_uv=False)[...,0]
def clip(A):
    U,s,V=np.linalg.svd(A)
    return U@(np.minimum(s,1.)[...,None]*V)
def transpose(A):return A.swapaxes(-1,-2)
def average(A):return (A+transpose(A))*.5
def scale(A):return A/np.maximum(1.,norm(A))[...,None,None]
def nearest(A):
    """Return a closest reciprocal passive sample, its distance and branch (1..4).
    Input shape (...,2,2), equal real reference impedances. Use finite ordinary-scale
    data. A symmetric input can have more than one minimizer. Returns one of them.
    """
    S=np.asarray(A,complex)
    if S.shape[-2:]!=(2,2) or not np.isfinite(S).all():raise ValueError("finite complex 2x2 matrices required")
    shape=S.shape[:-2]
    S=S.reshape(-1,2,2)
    a,b,c,d=S[:,0,0],S[:,0,1],S[:,1,0],S[:,1,1]
    skew=(b-c)*.5
    t=abs(skew)
    phase=np.where(t==0,1.,skew/np.where(t==0,1.,t))
    q=np.stack([(a+d)*.5,(a-d)*(-.5j),(b+c)*(-.5j)],axis=1)*phase.conj()[:,None]
    p=q.real;r=q.imag
    length=lambda u:np.hypot(np.hypot(u[:,0],u[:,1]),u[:,2])
    R=length(r);pn=length(p)
    e=np.where((R>0)[:,None],r/np.where(R==0,1.,R)[:,None],p/np.where(pn==0,1.,pn)[:,None])
    h=np.sum(e*p,axis=1);w=p-h[:,None]*e
    Q=length(w);rho=np.hypot(h,Q+R);m=np.hypot(Q,t);H=np.hypot(h,R+m)
    v=np.sqrt(np.maximum(0,(1.-R)*(1.+R)))
    a0=np.maximum(1.,rho)
    z=(Q+R)/a0
    branch=np.select([rho<=1.,z>=R,(R<1.)&(R*(abs(h)-v)<=v*m)],[1,2,3],default=4)
    d=np.select([branch==1,branch==2,branch==3],
                [t,np.hypot(rho-1.,t),np.hypot(abs(h)-v,m)],default=H-1.)
    x=p.copy();y=r.copy()
    i=branch==2
    x[i]=(h[i]/a0[i])[:,None]*e[i]+((z[i]-R[i])/np.where(Q[i]==0,1.,Q[i]))[:,None]*w[i]
    i=branch==3
    x[i]=(np.sign(h[i])*v[i])[:,None]*e[i]
    i=branch==4
    x[i]=(h[i]/H[i])[:,None]*e[i];y[i]=((R[i]+m[i])/H[i])[:,None]*e[i]
    u,vv,w=(x+1j*y).T
    X=phase[:,None,None]*np.stack([u+1j*vv,1j*w,1j*w,u-1j*vv],axis=1).reshape(-1,2,2)
    return X.reshape(*shape,2,2),d.reshape(shape),branch.reshape(shape)
def lower(S):
    t=abs(S[...,0,1]-S[...,1,0])*.5
    return np.maximum(norm(S)-1,np.hypot(t,np.maximum(norm(average(S))-1,0)))
def competitors(S):
    A=average(S)
    ans=dict(average_clip=clip(A),average_scale=scale(A),clip_average=average(clip(S)),scale_average=average(scale(S)))
    return {k:average(M)for k,M in ans.items()}
