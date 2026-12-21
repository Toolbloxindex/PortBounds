"""Independent check of row approximation, polar dual and a two-dimensional ray."""
import numpy as np
from scipy.optimize import minimize_scalar
import time,math
from collections import Counter
def adj(A):return A.conj().T
def sv(A):return np.linalg.svd(A,compute_uv=False)
def nuc(A):return sum(sv(A))
def op(A):return sv(A)[0]
def prox_ball(A,spectral):
    U,v,W=np.linalg.svd(A,full_matrices=False)
    if spectral:q=np.minimum(v,1.)
    else:q=np.maximum(v-max(0,np.max((np.cumsum(v)-1)/np.arange(1,len(v)+1))),0)
    return U@(q[:,None]*W)
def stack(A,F):return np.vstack([A,F])
def iterate(A,F,tol=1.e-9,limit=80000):
    M=stack(A,F);m=len(A)
    X=np.zeros_like(A);U=np.zeros_like(M)
    Xold=X
    best,dual=np.inf,0.
    for i in range(limit):
        G=M.copy();G[:m]-=2*X-Xold
        U=prox_ball(U+.97*G,True)
        Xold,X=X,prox_ball(X+.97*U[:m],False)
        if i%50==0:
            obj=nuc(stack(A-X,F))
            if obj<best:best=obj;opt=X.copy()
            dual=max(dual,np.vdot(M,U).real-op(U[:m]))
            if best-dual<tol:break
    assert nuc(opt)<1+1e-10 and best>=dual-1e-10
    return opt,dual,best,i+1
def sqrtm(H):
    v,V=np.linalg.eigh(H);return (V*np.sqrt(np.maximum(0,v)))@adj(V)
def inverse(H):return np.linalg.inv(H)
def short(D,J):
    return inverse(adj(J)@inverse(D)@J)
def two_case(D,J,weight,d):
    cap=short(D,J)
    v,Q=np.linalg.eigh(cap)
    g,h=v
    H=adj(Q)@weight@Q
    b=abs(H[0,1]);phase=H[0,1]/b if b else 1.
    def candidate(x):
        y=d-x
        a=H[0,0].real*y+H[1,1].real*x
        t=2*b*x*y/(a+np.sqrt(max(0,a*a-4*b*b*x*y)))
        t=min(t,np.sqrt(max(0,(g-x)*(h-y))))
        Y=np.array([[x,t*phase],[t*np.conj(phase),y]])
        return (a-2*b*t)/(x*y-t*t),Q@Y@adj(Q)
    lo=max(0.,d-h);hi=min(g,d)
    assert lo<hi
    sol=minimize_scalar(lambda x:candidate(x)[0],bounds=(lo,hi),method="bounded",options={"xatol":1.e-13})
    phi,Y=candidate(sol.x)
    E=J@Y@adj(J)
    assert np.min(np.linalg.eigvalsh(D-E))>-1e-10 and np.min(np.linalg.eigvalsh(Y))>1.e-12
    assert abs(np.trace(E)-d)<1e-11
    return E,phi
def ray(rng,complex_):
    D=np.diag([.8,.64,.22]).astype(complex if complex_ else float)
    Z=rng.normal(size=(3,2))
    if complex_:Z=Z+1j*rng.normal(size=Z.shape)
    J=np.linalg.qr(Z)[0]
    F=np.diag([2.,.35])@adj(J)
    d=np.trace(D).real-1.
    W=adj(F@J)@(F@J)
    E,phi=two_case(D,J,W,d)
    R=sqrtm(adj(F)@F)
    print("RAY",complex_,"unconstrained feasible margin",min(np.linalg.eigvalsh(D-d*R/nuc(R))),"phi",phi)
    for t in [.2,.1,.05,.025,.0125]:
        X,l,u,i=iterate(D,t*F)
        print("   radius",t,"iterations",i,"gap",u-l,"matrix_error",op(X-(D-E)),"coefficient",2*(l-d)/t**2,2*(u-d)/t**2)
        assert l<=d+.5*t*t*phi+1e-8
        assert u-l<1e-7
def cases(rng):
    for complex_ in [False,True]:
        for m,n,k,r,p in [(4,4,2,2,2),(4,5,3,3,3),(4,5,1,3,1),(4,4,1,4,1),(5,5,3,4,2),(5,5,4,5,4),(3,5,4,3,4),(4,6,5,3,5)]:
            def unit(m,r):
                V=rng.normal(size=(m,r))
                if complex_:V=V+1j*rng.normal(size=V.shape)
                return np.linalg.qr(V)[0]
            A=unit(m,r)@np.diag(np.linspace(.95,.49,r))@adj(unit(n,r))
            T=unit(k,p)@np.diag(np.linspace(.58,.13,p))@adj(unit(n,p))
            U,s,V=np.linalg.svd(stack(A,T),full_matrices=False)
            N=int(sum(s>1e-8))
            A=A@adj(V[:N]);T=T@adj(V[:N])
            H=np.diag(s[:N])
            C0=U[m:,:N]
            B=np.linalg.svd(C0,full_matrices=True)[2]
            K=adj(B[p:,:])
            gamma=float(np.trace(short(H,K)).real) if K.shape[1] else 0
            floor=sum(s)-1.
            X,l,u,i=iterate(A,T,1e-8,30000)
            print("GEN",complex_,(n,r,p),"N",N,"gamma",round(gamma,6),"above_triangle",u-floor,"gap",u-l,"iter",i)
            if gamma>=1.:assert l<=floor+1e-8
            if gamma<1.:assert u>floor-1e-8
            Z=adj(np.linalg.svd(T,full_matrices=True)[2][p:,:])
            if Z.shape[1]:
                W=adj(Z)@adj(A)@A@Z
                def phi(t):
                    M=stack(A,t*T)
                    H=sqrtm(adj(M)@M)
                    return np.trace(W@inverse(adj(Z)@H@Z)).real
                vals=[phi(t)for t in [1e-4,.03,.3,1.,2.,5.,100.,1e3]]
                assert np.max(np.diff(vals))<1e-6
                assert vals[-1]>=nuc(A@Z)-1e-7
                assert abs(vals[3]-gamma)<1e-8
if __name__=="__main__":
    assert __debug__
    t=time.process_time();rng=np.random.default_rng(20261221)
    ray(rng,False);ray(rng,True);cases(rng)
    print("PASS CPU",time.process_time()-t)
