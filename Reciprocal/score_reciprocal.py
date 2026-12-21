"""Score common and adversarial nearest reciprocal competitors, all frozen real files."""
from reciprocal import *
import returns as rv
import score_return as sr
from collections import Counter,defaultdict
import zipfile,json,time
def alternatives(S):
    A=average(S)
    ans=competitors(S)
    U,s,V=np.linalg.svd(A)
    W=transpose(U.conj())@S@transpose(V.conj())
    g,h=W[:,0,1],W[:,1,0];a,b=s.T
    z=b+np.maximum(0,a-1)*g/np.where(abs(h)>1e-14,h.conj(),1.)
    for name,w in [("orthogonal",z/np.maximum(abs(z),1.)),("fallback",np.where(abs(z)<=1.,z,np.minimum(b,1.)))]:
        ans[name]=average(U@(np.stack([np.minimum(a,1.),w],axis=1)[:,:,None]*V))
    return ans
def inputs():
    yield from sr.files("held")
    with zipfile.ZipFile(sr.cache/"nist.zip") as z:
        for name in sorted(n for n in z.namelist() if n.lower().endswith(".s2p")):
            yield "nist",name,z.read(name),None
def check(S,f):
    X,d,k=nearest(S)
    assert np.max(abs(norm(X-S)-d))<1e-9 and np.max(norm(X))<=1+1e-9 and np.all(X==transpose(X))
    lo=lower(S)
    t=abs(S[:,0,1]-S[:,1,0])*.5
    passive=np.maximum(norm(S)-1,0.)
    assert np.max(lo-d)<1e-9
    ans=alternatives(S)
    for Z in ans.values():
        assert np.max(norm(Z))<1+1e-9 and np.all(Z==transpose(Z))
    D={n:norm(Z-S)for n,Z in ans.items()}
    easy=np.min([D[n] for n in ["average_clip","average_scale","clip_average","scale_average"]],axis=0)
    hard=np.min(list(D.values()),axis=0)
    assert np.max(d-hard)<1e-9
    count=lambda b:int(np.sum(b))
    c=dict(n=len(S),symmetric=count(t==0),above=count(passive>1e-10),loose_simple=count(d-np.maximum(t,passive)>1e-9),loose_combined=count(d-lo>1e-9),
           better_easy=count(easy-d>1e-4),better_hard=count(hard-d>1e-4),
           better_easy_1pct=count(easy-d>np.maximum(.01*d,1e-9)),better_hard_1pct=count(hard-d>np.maximum(.01*d,1e-9)))
    for i in [1,2,3,4]:c["case"+str(i)]=count(k==i)
    for u in [.001,.01,.05]:
        c["feas"+str(u)]=count(d<=u-1e-10)
        c["easy"+str(u)]=count((d<=u-1e-10)&(easy>u+1e-10))
        c["hard"+str(u)]=count((d<=u-1e-10)&(hard>u+1e-10))
        c["ties"+str(u)]=count((abs(d-u)<1e-10)|(abs(easy-u)<1e-10)|(abs(hard-u)<1e-10))
        c["unproved"+str(u)]=count((lo<=u-1e-10)&(d>u+1e-10))
    for load,g in sr.LOADS:
        p=abs(rv.loaded(X,g))**2-.1
        q=abs(rv.loaded(ans["average_clip"],g))**2-.1
        flip=(p*q<0)&(abs(p)>1e-10)&(abs(q)>1e-10)
        c["flip"+str(load)]=count(flip)
        c["flip_easy"+str(load)]=count(flip&(easy-d>1e-4))
        c["flip_hard"+str(load)]=count(flip&(hard-d>1e-4))
    j=np.argmax(hard-d)
    return c,dict(freq=f[j],d=d[j],best=hard[j],gap=hard[j]-d[j],easy_gap=float(np.max(easy-d)))
def main():
    t=time.process_time()
    cnt=defaultdict(Counter);pos=defaultdict(Counter);mx={}
    with open("reciprocal.jsonl","x")as out:
        for group,name,raw,ok in inputs():
            f,S,_=sr.read(raw)
            c,peak=check(S,f)
            cnt[group].update(c);pos[group].update({k:1 for k,v in c.items()if v>0})
            if group not in mx or peak["gap"]>mx[group]["gap"]:mx[group]=dict(name=name,**peak)
            print(json.dumps(dict(group=group,name=name,counts=c,peak=peak),allow_nan=False),file=out)
    for g in sorted(cnt):
        print(g,"counts",json.dumps(cnt[g]))
        print(g,"files",json.dumps(pos[g]));print(g,"max",json.dumps(mx[g]))
    print("CPU",round(time.process_time()-t,3))
if __name__=="__main__":
    assert __debug__
    main()
