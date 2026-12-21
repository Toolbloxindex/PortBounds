"""Boundary-only decision count for symmetric point samples. See PLAN_LIMITS.md."""
import numpy as np
import returns as rv
import score_return as sr
from reciprocal import average,norm
from collections import Counter,defaultdict
import time,sys
def boundary(A,g):
    a,b,P,Q=A;d=a-1
    k,l,F=rv.criterion(P,Q,g,10.)
    z=[]
    for c,r in [(0.,1.),(b,d)]:
        slope=l+k*c
        u=np.where(abs(slope)>0,slope/np.where(abs(slope)>0,abs(slope),1.),1.)
        z.extend([c+r*u,c-r*u])
    ix=(b>0)&(b+d>=1)&(b>=abs(1-d))
    x=np.clip((1+(b-d)*(b+d))/(2*np.where(b==0,1,b)),-1.,1.)
    # 1−x factored near the tangency when a approaches b.
    yy=np.sqrt(np.maximum(0,(a-b)*(a+b)*(b+1-d)*(b+d-1)))/(2*np.where(b==0,1,b))
    z.extend([np.where(ix,x+s*1j*yy,1.) for s in (1,-1)])
    # Axis representatives cover concentric, constant and tangent cases.
    z.extend([np.maximum(-1,b-d),np.minimum(1,b+d)])
    z=np.asarray(z)
    legal=(abs(z)<=1+5e-12)&(abs(z-b)<=d+5e-12)
    assert np.all(np.any(legal,axis=0))
    h=F(z)
    imin=np.argmin(np.where(legal,h,np.inf),axis=0)
    imax=np.argmax(np.where(legal,h,-np.inf),axis=0)
    chosen=[z[i,np.arange(z.shape[1])] for i in [imin,imax]]
    for w in chosen:
        # Inverse direction formula for the respective boundary arcs.
        v=np.where(abs(abs(w-b)-d)<abs(abs(w)-1),(b-w)/d,(b-a*w)/(a-b*w))
        assert np.max(abs(abs(v)-1))<5e-7
        u=v/abs(v)
        z0=b-d*u
        expected=np.where(abs(z0)<=1,z0,(b-a*u)/(a-b*u))
        assert np.max(abs(w-expected))<1e-6
    lo,hi=map(F,chosen)
    return (lo< -rv.E)&(hi>rv.E),np.minimum(-lo,hi)
def run(mode):
    t=time.process_time();counts=defaultdict(Counter);pos=defaultdict(Counter);allc=Counter()
    for group,n,raw,ok in sr.files(mode):
        if group not in ["dev","wafer_repeat"]:continue
        f,S,m=sr.read(raw)
        S=average(S) if ok is None else S[ok]
        A=rv.basis(S);active=A[0]>1+1e-10
        if not np.any(active):continue
        A=tuple(v[active]for v in A);a,b,P,Q=A
        near=(a-b)<=1e-8*np.maximum(a,1.)
        allc.update(total=len(a),near=int(sum(near)))
        for load,g in sr.LOADS:
            C=rv.extrema(*A,g)
            mixed=C["cls"]==0
            use=mixed&~near
            ctr=Counter(ambiguous=int(sum(mixed)),ambiguous_near=int(sum(mixed&near)))
            if np.any(near):
                # If both singular values exceed 1, all allowable coefficients
                # lie within a small proven radius from +1.
                iz=near&(b>=1)
                if np.any(iz):
                    v=np.sqrt((a[iz]-b[iz])*(a[iz]+b[iz]-2)/b[iz])
                    X=(P+Q)[iz]
                    H=abs(rv.loaded(X,g))
                    # Difference of loaded input maps at two contractions is bounded
                    # by ||delta|| / (1-|g|)^2 from the triangular resolvent identity.
                    oknear=abs(H-10**(-.5))>v/(1-abs(g))**2+1e-7
                    ctr["unresolved_near"]=int(sum(~oknear))
                ctr["other_near"]=int(sum(near&(b<1)))
            if np.any(use):
                B=tuple(v[use] for v in A)
                h,depth=boundary(B,g)
                ctr.update(direction=int(sum(h)),inside_only=int(sum(~h)),
                    robust=int(sum(h&(depth>1e-6))),small=int(sum(h&(a[use]<=1.01))),
                    hidden=int(sum(h&~C["conventional"][use])))
            counts[load].update(ctr)
            pos[load].update({k:1 for k,v in ctr.items() if v>0})
    print("sample",dict(allc))
    for k in sorted(counts):print(k,dict(counts[k]),"files",dict(pos[k]))
    print("total",dict(sum(counts.values(),Counter())),"CPU",time.process_time()-t)
if __name__=="__main__":
    assert __debug__
    for mode in ["held","dev"]:run(mode)
