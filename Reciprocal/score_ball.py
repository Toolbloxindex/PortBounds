from ball import *
from collections import Counter,defaultdict
import score_return as sr
import time,sys,json
def synthetic():
    rng=np.random.default_rng(20261222)
    n=4096
    U=rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
    E=rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
    X=average(U);X=X/np.maximum(1.,norm(X))[:,None,None]
    d=10**rng.uniform(-4,-.6,n)
    S=X+d[:,None,None]*E/norm(E)[:,None,None]
    for g in [0.,1/3,-1/3,.2+.3j]:
        c,z=screen(S,d+1e-5,g,True)
        y=abs(loaded(X,g))
        assert np.all(c["feasible"])
        assert np.all((z["lo"]<=y+1e-9)&(z["hi"]>=y-1e-9))
        assert np.all(~c["all_clear"] | (y<LEVEL))
        assert np.all(~c["all_fail"] | (y>LEVEL))
        print("PASS",n,"synthetic",g,"gains",sum(c["gain"]))
def collect():
    by=defaultdict(list)
    for group,n,raw,ok in sr.files("held"):
        if group!="wafer_repeat":continue
        f,S,m=sr.read(raw)
        band,tname=n.split("/")[-2:]
        name=band+"/"+tname.split("RA_")[0].rstrip("_")
        by[name].append((n,f,S))
    for k in sorted(by):
        if not k.endswith("P1"):continue
        one,two=by[k],by[k[:-1]+"2"]
        f=one[0][1]
        assert len(two)==10 and all(np.array_equal(f,g)for n,g,S in one+two)
        def distances(H):
            S=np.stack([Z for n,g,Z in H])
            i,j=np.triu_indices(len(H),1)
            return norm(S[i]-S[j])
        P=distances(one)
        worst=np.max(P,axis=0)
        Q=distances(two)
        i,j=np.triu_indices(len(one),1)
        p=np.argmax(P,axis=0)
        winners=[(one[u][0],one[v][0])for u,v in zip(i[p],j[p])]
        yield k[:-3],f,one,two,worst,Q,winners
def study():
    start=time.process_time()
    summary=defaultdict(Counter);coverage=Counter()
    examples={};bands=Counter()
    for name,f,one,two,delta,Q,pairs in collect():
        cov=Counter(freq=len(f),pairs=Q.size,covered=int(np.sum(Q<=delta+1e-12)),every=int(np.sum(np.max(Q,axis=0)<=delta+1e-12)))
        print(name,"coverage",dict(cov));coverage.update(cov)
        for load,g in sr.LOADS:
            by=Counter();groups=set()
            for n,fr,S in two:
                c,z=screen(S,delta,g)
                by.update({k:int(sum(v))for k,v in c.items()})
                if "gain" not in c:continue
                groups.update(np.flatnonzero(c["gain"]))
                for kind in ["gain","passive","reciprocity","final"]:
                    for j in np.flatnonzero(c[kind][z["index"]]):
                        i=int(z["index"][j])
                        m=max(z["lo"][j]-LEVEL,LEVEL-z["hi"][j])
                        key=kind+"_"+str(load)
                        if key in examples and examples[key]["margin"]>=m:continue
                        examples[key]=dict(name=n,port1_pair=pairs[i],index=i,hz=f[i],load=load,margin=m,
                             **{a:float(v[j])for a,v in z.items()if a!="index"})
            by.update(groups_gain=len(groups))
            if by["gain"]:bands[name]+=by["gain"]
            print(name,load,dict(by));summary[load].update(by)
    print("COVERAGE",dict(coverage))
    for load,cnt in sorted(summary.items()):print("TOTAL",load,dict(cnt))
    print("BANDS",dict(bands))
    print("TOTAL",dict(sum(summary.values(),Counter())))
    print("CPU",round(time.process_time()-start,3))
    with open("ball_examples.json","x")as out:json.dump(examples,out,indent=2,allow_nan=False)
if __name__=="__main__":
    assert __debug__
    if sys.argv[1:]==["synthetic"]:synthetic()
    elif sys.argv[1:]==["study"]:study()
    else:raise SystemExit("use synthetic or study")
