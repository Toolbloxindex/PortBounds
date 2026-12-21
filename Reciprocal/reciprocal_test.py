"""Independent LP exchange reference uses original matrix coordinates and SVD cuts."""
import warnings,json,time
from collections import Counter
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from reciprocal import nearest,norm,lower,average,transpose,competitors
B=np.array([[[1,0],[0,0]],[[0,1],[1,0]],[[0,0],[0,1]]],complex)
B=np.concatenate((B,1j*B))
def lp(S,maxiter=256,tol=4e-6):
    C=[];rhs=[]
    X=np.zeros_like(S)
    top=float(norm(S));bottom=0.
    for i in range(maxiter):
        for j,M in enumerate([X,S-X]):
            U,s,V=np.linalg.svd(M)
            for h in range(2):
                W=np.outer(U[:,h],V[h,:])
                a=np.einsum("xy,nxy->n",W.conj(),B).real
                if j==0:C.append([*a,0.]);rhs.append(1.)
                else:C.append([*(-a),-1.]);rhs.append(-np.vdot(W,S).real)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="Unrecognized options detected",category=OptimizeWarning)
            sol=linprog([0]*6+[1],A_ub=C,b_ub=rhs,bounds=[(-1.,1.)]*6+[(0.,None)],method="highs-ds",
                     options=dict(threads=1,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        if not sol.success:raise RuntimeError(sol.message)
        bottom=max(bottom,float(sol.fun))
        X=np.einsum("n,nxy->xy",sol.x[:6],B)
        W=X/max(float(norm(X)),1.)
        top=min(top,float(norm(S-W)))
        if top-bottom<tol:break
    return bottom,top,i+1
def stress():
    rng=np.random.default_rng(20261222)
    N=14000
    S=(rng.normal(size=(N,2,2))+1j*rng.normal(size=(N,2,2)))*10.**rng.uniform(-1.5,.4,size=(N,1,1))
    S[:4000]=average(S[:4000])
    S[500:4000,0,1]+=10.**rng.uniform(-14.,-3.,size=3500)*np.exp(2j*np.pi*rng.random(3500))
    S[4000:4200]=S[4000:4200].real
    S[4200:4300]=np.eye(2)[None,:,:]*np.linspace(0,2,100)[:,None,None]
    S[4300:4400]=np.array([[0,1],[-1,0]])*np.linspace(0,3,100)[:,None,None]
    S[4400:4500]=np.array([[.9j,1],[-1,-.9j]])*np.linspace(0,2,100)[:,None,None]
    S[4500:4600]=np.array([[1.1+.2j,1],[-1,1.1+.2j]])*np.linspace(.1,2,100)[:,None,None]
    S[4600:4700]=np.array([[1.02+.4j,.2],[-.2,1.02+.4j]])*np.linspace(.5,1.5,100)[:,None,None]
    X,d,b=nearest(S)
    gap=np.max(abs(norm(X-S)-d))
    assert np.max(norm(X))<=1+1e-9 and gap<1e-9
    assert np.all(X==transpose(X))
    lb=lower(S)
    assert np.max(lb-d)<1e-9
    assert all(np.max(d-norm(S-V))<1e-9 for V in competitors(S).values())
    assert set(b)=={1,2,3,4}
    rev=S[:,::-1,::-1];Y,e,_=nearest(rev)
    assert np.max(abs(e-d))<1e-9
    phase=np.exp(2j*np.pi*rng.random((N,2)))
    F=phase[:,None,:]*phase[:,:,None]
    Z,h,_=nearest(F*S)
    assert np.max(abs(h-d))<1e-9
    # In the nonunique or nearly nonunique regime compare values. A tiny change in
    # skew direction is relatively ill-conditioned there, changing the selected X.
    valid=abs(S[:,0,1]-S[:,1,0])>1e-6
    xgap=np.max(norm(Z[valid]-(F*X)[valid]))
    print("stress",N,"cases",dict(Counter(map(int,b))),"distance_error",gap,"congruence_distance",np.max(abs(h-d)),"congruence_X_nonsymmetric",xgap)
    assert xgap<1e-8
    for i in range(1,5):
        sel=b==i
        print("branch",i,"combined_lower_slack",float(max(d[sel]-lb[sel])))
    return S
def checklp():
    rng=np.random.default_rng(82712)
    cases=[(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))*k for k in (.2,.45,.75,1.1) for i in range(5)]
    cases.extend([np.array([[1.02+.4j,.2],[-.2,1.02+.4j]]),
                  np.array([[1.1+.1j,1],[-1,1.1+.1j]]),
                  np.array([[.05,1.03],[-.98j,.04j]]),
                  np.array([[1.01,0],[0,1.01]],complex)])
    a=np.asarray(json.load(open("example.json"))["original"])
    cases.append(a[:,:,0]+1j*a[:,:,1])
    for i,S in enumerate(cases):
        a,b,count=lp(S)
        X,d,k=nearest(S)
        print("LP",i,int(k),float(d),a,b,count,b-a,flush=True)
        assert a<=float(d)+5e-7 and b>=float(d)-5e-7
        assert b-a<5e-6
if __name__=="__main__":
    assert __debug__
    t=time.process_time()
    stress();checklp()
    print("PASS CPU",time.process_time()-t)
