"""Adverse controls for the known repeat panel, plus a CC BY excerpt."""
import numpy as np
from collections import defaultdict, Counter
import itertools,math,sys,json,time,zipfile,hashlib
import returns as r
from score_return import files,read,LOADS
TARGET="data/Repeatability Assessment/G-Band/Thru_0107_P2_RA_8__CORR.S2P"
HZ=200e9
def pick(A,mask):return tuple(t[mask] for t in A)
def db(X,g):return -20*np.log10(abs(r.loaded(X,g)))
def norm(X):return np.linalg.svd(X,compute_uv=False)[:,0]
def lens(S):
    A=r.basis(S)
    active=A[0]>1+1e-10
    return active,pick(A,active)
def reciprocal(A):
    a,b,P,Q=A;d=a-1
    u=P[:,0,1]-P[:,1,0];v=Q[:,0,1]-Q[:,1,0]
    with np.errstate(divide="ignore",invalid="ignore"):
        z=-u/v
        residual=np.maximum(abs(z)-1,abs(z-b)-d)
    sure=abs(v)>1e-9
    no=(sure&(residual>1e-8))|((~sure)&(abs(u)>2e-8))
    yes=sure&(residual < -1e-8)
    return dict(no=no,yes=yes,edge=~(no|yes))
def angle(A,C,g):
    a,b,P,Q=A;d=a-1
    k,l,F=r.criterion(P,Q,g,10.)
    xi=lambda x:np.clip(x,np.maximum(-1,b-d),np.minimum(1,b+d))
    inner=-l/np.where(k!=0,k,1)
    probe=[b/a,np.minimum(1,b),xi(-np.inf),xi(np.inf),xi(inner.real),inner]
    x=np.clip((1+(b-d)*(b+d))/(2*np.where(b==0,1,b)),-1,1)
    y=np.sqrt((1-x)*(1+x))
    probe.extend([x+1j*y,x-1j*y])
    def vote(z):
        good=(abs(z)<=1+r.BAND)&(abs(z-b)<=d+r.BAND)
        h=F(z)
        return np.any((h< -r.E)&good,axis=0),np.any((h>r.E)&good,axis=0)
    pos,neg=vote(np.asarray(probe))
    out={}
    for n in (8,16,64,256):
        ph=np.exp(2j*np.pi*np.arange(n)/n)[:,None]
        for z in [ph,b[None,:]+d[None,:]*ph]:
            p,m=vote(z)
            pos|=p;neg|=m
        det=pos&neg
        assert np.all(~det|(C["cls"]==0))
        out[n]=int(np.sum((C["cls"]==0)&~det))
    return out
def make_exhibit(f,n,raw,S,A,C,g,j):
    a,b,P,Q=A
    ser=lambda m:np.stack([m.real,m.imag],axis=-1).tolist()
    t=S[j]
    h={"scale":t/a[j],"clip":P[j]+min(1,b[j])*Q[j],"low":P[j]+C["zlo"][j]*Q[j],"high":P[j]+C["zhi"][j]*Q[j]}
    data=dict(member=n,bytehash=hashlib.sha256(raw).hexdigest(),row_index_0=int(np.flatnonzero(f==HZ)[0]),hz=HZ,
              authors="Liam Ausden, Nick Ridler, Andrej Rumiantsev, Jon Martens and Xiaobang Shang",
              source="https://doi.org/10.5281/zenodo.22658069",
              license="https://creativecommons.org/licenses/by/4.0/",changes="One sample rearranged to rows [S11,S12], [S21,S22], real and imaginary pairs. Corrections and calculations are this study's.",
              original=ser(t),source_ohm=50,load_ohm=25,target_db=10,nearest_distance=a[j]-1,
              sigma=norm(t[None])[0],corrected={})
    for k,W in h.items():
        data["corrected"][k]=dict(X=ser(W),sigma=norm(W[None])[0],distance=norm((W-t)[None])[0],
            db25=db(W[None],g)[0],db50=db(W[None],0.)[0])
    with open("example.json","x",encoding="utf-8")as out:json.dump(data,out,indent=2,allow_nan=False)
def summary():
    t=time.process_time()
    by=defaultdict(list);raws={};degree=Counter();ang=Counter();data=[];logs=[]
    for group,n,raw,ok in files("held"):
        if group!="wafer_repeat":continue
        f,S,m=read(raw)
        band,tname=n.split("/")[-2:]
        name=band+"/"+tname.split("RA_")[0].rstrip("_")
        by[name].append((n,f,S))
        if n==TARGET:raws[n]=raw
    gaps=[];dist=[];byband=defaultdict(Counter)
    for name,batch in sorted(by.items()):
        fs=batch[0][1]
        assert all(np.array_equal(f,fs) for n,f,S in batch),name
        nt=len(batch);band=name.split("/")[0];bb=byband[band]
        M=np.stack([S for n,f,S in batch])
        ij=np.triu_indices(nt,1)
        pair=M[ij[0]]-M[ij[1]]
        normpair=norm(pair.reshape(-1,2,2)).reshape(len(ij[0]),-1)
        medpair=np.median(normpair,axis=0)
        pop={}
        for load,g in LOADS:
            vals=db(M.reshape(-1,2,2),g).reshape(nt,-1)
            pop[load]=vals
        for n,f,S in batch:
            mask,A=lens(S);a,b,P,Q=A
            gaps.extend(a-b)
            Z=S[mask];dist.extend(zip(a-1,medpair[mask]))
            pos=reciprocal(A)
            degree.update({k:int(np.sum(v))for k,v in pos.items()})
            bb.update(total=len(S),violations=len(Z))
            T=(S+S.transpose(0,2,1))*.5
            keep,AS=lens(T)
            bb.update(sym_violations=int(sum(keep)))
            for load,g in LOADS:
                C=r.extrema(*A,g,10);r.check(Z,A,C,g)
                amb=C["cls"]==0
                bb.update(ambiguous=int(sum(amb)),hidden=int(sum(amb&~C["conventional"])))
                degree.update({"amb_"+k:int(sum(v&amb)) for k,v in pos.items()})
                if np.any(keep):
                    D=r.extrema(*AS,g,10);r.check(T[keep],AS,D,g)
                    for w in (D["zlo"],D["zhi"]):
                        X=AS[2]+w[:,None,None]*AS[3]
                        assert np.max(abs(X[:,0,1]-X[:,1,0]))<1e-9
                    dboth=np.zeros(len(f),bool);dboth[keep]=D["cls"]==0
                    bb.update(sym_ambiguous=int(sum(dboth)),sym_hidden=int(sum(dboth[keep]&~D["conventional"])),
                              sym_overlap=int(sum(amb&dboth[mask])))
                ang[int(load),"stable_unresolved"]+=int(sum((~amb)&~C["relaxed"]))
                sel=amb&~C["corners"]
                if np.any(sel):
                    sub={k:v[sel]for k,v in C.items()}
                    narrow=angle(pick(A,sel),sub,g)
                    for count,miss in narrow.items():ang[int(load),count]+=miss
                zlo=db(P+C["zlo"][:,None,None]*Q,g)
                zhi=db(P+C["zhi"][:,None,None]*Q,g)
                clip=db(P+np.minimum(b,1.)[:,None,None]*Q,g)
                scale=db(Z/a[:,None,None],g)
                raw=pop[load][:,mask]
                p0,p25,p50,p75,p100=np.quantile(raw,[0,.25,.5,.75,1],axis=0)
                for j in np.flatnonzero(amb):
                    data.append(dict(name=n,band=band,hz=f[mask][j],load=load,hidden=int(not C["conventional"][j]),
                              repeat_range=p100[j]-p0[j],repeat_iqr=p75[j]-p25[j],witness_span=zlo[j]-zhi[j],
                              pair_diff=abs(scale[j]-clip[j]),norm_diff=a[j]-1,norm_repeat=medpair[mask][j],
                              repeat_cross=int(p0[j]<10<p100[j])))
                    if n==TARGET and f[mask][j]==HZ and load==25:
                        make_exhibit(f,n,raws[n],Z,A,C,g,j)
                        print("exhibit",json.dumps(data[-1]),"raw_db",json.dumps(raw[:,j].tolist()))
    print("minimum_gap",min(gaps),"repeats",len(dist))
    print("reciprocal",dict(degree))
    print("angle",dict(ang))
    for k,b in sorted(byband.items()):print("band",k,dict(b))
    print("band_total",dict(sum(byband.values(),Counter())))
    d,w=np.array(dist).T
    print("norm_ratios",len(d),int(sum(d>w)),float(np.median(d/w)),float(np.median(d)),float(np.median(w)))
    for k in ["all","hidden"]+sorted(byband):
        subset=[v for v in data if k=="all" or k=="hidden" and v["hidden"] or k==v["band"]]
        if not subset:print("none",k);continue
        arr={key:np.asarray([v[key] for v in subset]) for key in ["repeat_iqr","repeat_range","witness_span","pair_diff","norm_diff","norm_repeat","repeat_cross"]}
        counts={key:float(np.median(x))for key,x in arr.items()}
        counts.update(n=len(subset),cross=int(np.sum(arr["repeat_cross"])),exceeds_range=int(sum(arr["witness_span"]>arr["repeat_range"])),
             exceeds_iqr=int(sum(arr["witness_span"]>arr["repeat_iqr"])),exceeds_norm=int(sum(arr["norm_diff"]>arr["norm_repeat"])))
        print("repeat",k,json.dumps(counts))
    print("CPU",round(time.process_time()-t,3))
def small():
    t=time.process_time();roll=defaultdict(Counter);gaps=[];fpos=defaultdict(Counter);smallamb=[]
    for group,n,raw,ok in files("dev"):
        f,S,meta=read(raw)
        A=lens(S[ok])[1]
        a,b,P,Q=A;gaps.extend(a-b)
        for load,g in LOADS:
            C=r.extrema(*A,g,10.)
            clo=C["cls"]==0
            edges=[0,.001,.01,.05,.1,np.inf]
            for i,(l,h)in enumerate(zip(edges[:-1],edges[1:])):
                mask=(a-1>l)&(a-1<=h)
                vals=dict(violations=int(sum(mask)),ambiguous=int(sum(mask&clo)),hidden=int(sum(mask&clo&~C["conventional"])))
                roll[load,i].update(vals);fpos[load,i].update({k:1 for k,v in vals.items() if v>0})
    for k,c in sorted(roll.items()):print(k,dict(c),"files",dict(fpos[k]))
    print("minimum_gap",min(gaps),"CPU",round(time.process_time()-t,3))
if __name__=="__main__":
    assert __debug__
    if sys.argv[1:]==["repeat"]:summary()
    elif sys.argv[1:]==["small"]:small()
    else:raise SystemExit("use repeat or small")
