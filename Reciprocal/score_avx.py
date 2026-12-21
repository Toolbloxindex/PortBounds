"""Independent KYOCERA transfer and historical through controls. No network calls."""
import collections,time,json,sys,hashlib
import numpy as np
from avx_inventory import chosen
from search_ball import *
from score_ball import collect
import score_return as sr
def avx():
    seen=set()
    for k in range(5):
        z,m,names=chosen(k)
        for n in names:
            try:
                raw=z.read(n)
                f,S,mode=sr.read(raw)
                assert len(f)>0 and mode["mode"]=="db"
            except Exception as e:
                print("ERR",k,n,type(e).__name__,e,flush=True)
                continue
            h=hashlib.sha256(np.column_stack([f,S.reshape(-1,4).real,S.reshape(-1,4).imag]).astype("<f8").tobytes()).hexdigest()
            if h in seen:
                print("DUP",k,n,flush=True);continue
            seen.add(h)
            if len(f)>401:
                i=np.linspace(0,len(f)-1,401).astype(int);S=S[i];f=f[i]
            yield str(k),n,f,S
def batches(mode):
    rows=[]
    if mode=="avx":
        for k,n,f,S in avx():rows.append((k,n,f,S,np.zeros(len(S))))
    else:
        for name,f,one,two,delta,Q,pairs in collect():
            for n,g,S in two:rows.append((name,n,f,S,delta))
    return (np.concatenate([np.repeat(a,len(f)) for a,n,f,S,d in rows]),
            np.concatenate([np.repeat(n,len(f))for a,n,f,S,d in rows]),
            np.concatenate([f for a,n,f,S,d in rows]),
            np.concatenate([S for a,n,f,S,d in rows]),
            np.concatenate([d for a,n,f,S,d in rows]))
FUN=[ordinary,projected,longsearch,propose]
def timing(allbundles):
    res={};times=[]
    for step in range(4):
        rt={}
        for h in range(4):
            fun=FUN[(h+step)%4]
            t=time.perf_counter();c=time.process_time()
            out=[fun(bundle)for bundle in allbundles]
            rt[fun.__name__]=[time.process_time()-c,time.perf_counter()-t]
            ok=[verify(bundle,M)for bundle,M in zip(allbundles,out)]
            if step==0:res[fun.__name__]=ok
            else:assert all(np.array_equal(a,b) for a,b in zip(ok,res[fun.__name__]))
        times.append(rt)
    median={fun.__name__:np.median([r[fun.__name__]for r in times[1:]],axis=0).tolist()for fun in FUN}
    return res,dict(times=times,median=median)
def cases(mode):
    assert __debug__
    t=time.process_time()
    family,name,f,S,delta=batches(mode)
    print("SAMPLE",len(S),len(np.unique(name)),dict(collections.Counter(map(str,family))),flush=True)
    pack=[]
    for load,g in sr.LOADS:
        if mode=="avx":rad=[np.full(len(S),.01),np.full(len(S),.05)]
        else:rad=[delta]
        for D in rad:
            out=outer(S,g,D)
            sel,bundle=prepare(S,g,D,out)
            pack.append((load,g,D,out,sel,bundle))
    print("SCREEN CPU",time.process_time()-t,"ready",list(map(lambda v:len(v[-1][0]),pack)),flush=True)
    res,times=timing([s[-1] for s in pack])
    with open(mode+"_times.json","x")as fh:json.dump(times,fh,indent=2)
    print("median",times["median"],flush=True)
    totals=collections.Counter();pos=collections.defaultdict(set);gained=collections.Counter()
    by=collections.defaultdict(collections.Counter);byload=collections.defaultdict(collections.Counter)
    lower_upper={}
    if mode=="avx":
        for load,g in sr.LOADS:
            idx,l,u,M=backwards(S,g)
            lower_upper[load]=(idx,l,u)
            np.savez(mode+"_reverse_"+str(load)+".npz",idx=idx,lower=l,upper=u)
            q=np.isfinite(u)
            delta_u=u[q]-l[q]
            print("REVERSE",load,len(idx),int(sum(q)),"at1e-4",int(sum(delta_u<1e-4)),"quantiles",np.quantile(delta_u,[0,.25,.5,.75,.9,1]).tolist() if sum(q)else [])
    for i,(load,g,D,out,sel,bundle) in enumerate(pack):
        labels={key:np.zeros(len(S),bool)for key in res}
        for key,z in res.items():labels[key][sel]=z[i]
        p,s,x,b=[labels[fun.__name__]for fun in FUN]
        pair=p|s|x|b
        labels.update(low=out["low"],high=out["high"],incompatible=out["bad"],near=~(out["fit"]|out["bad"]),
                      open=out["unknown"],union=pair,remain=out["unknown"]&~pair,beyond_simple=b&~p,
                      beyond_long=b&~x,long_only=x&~b,beyond_both=b&~x&~s,beyond_proposed=(x|s)&~b)
        assert np.all(~pair|out["unknown"])
        if mode=="avx":
            idx,l,u=lower_upper[load]
            assert not np.any((D[idx]<l-1e-9)&pair[idx])
            assert not np.any((D[idx]>u+1e-9)&~out["unknown"][idx])
        line=collections.Counter({k:int(sum(v))for k,v in labels.items()})
        print("DECISIONS",load,D[0] if mode=="avx" else "stress",dict(line))
        totals.update(line);byload[load].update(line)
        for k,v in labels.items():pos[k].update(name[v])
        for a in np.unique(family):
            bo=family==a
            by[str(a)].update({k:int(sum(v[bo]))for k,v in labels.items()})
        np.savez_compressed(mode+"_labels_"+str(i)+".npz",**labels)
    print("TOTAL",dict(totals))
    print("FILES",{k:len(v)for k,v in pos.items()})
    for k,v in sorted(by.items()):print("FAMILY",k,dict(v))
    for k,v in sorted(byload.items()):print("LOAD",k,dict(v))
    print("CPU",round(time.process_time()-t,4))
if __name__=="__main__":
    assert sys.argv[1:] in (["avx"],["through"])
    cases(sys.argv[1])
