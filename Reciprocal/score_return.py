"""Replay the three locked groups and the independent earlier development counts."""
import csv,hashlib,time,sys,json,zipfile,math,re
import numpy as np
from pathlib import Path
from collections import Counter
import returns as r
base=Path(__file__).resolve().parent
cache=base/"cache"
LOADS=((25,-1/3),(50,0.),(100,1/3))
def read(raw):
    rows=[];flags=set();h=None
    for line in raw.decode("latin1").splitlines():
        t=line.split("!")[0].strip()
        if not t:continue
        if t.startswith("#"):
            assert h is None
            h=t.lower().split()
            if h[0]=="#":h=h[1:]
            else:h[0]=h[0].lstrip("#")
            assert h[1]=="s" and h[2] in ["ma","ri","db"] and h[3]=="r" and float(h[4])==50 and len(h)==5,h
            continue
        if t[0] not in '"-.+0123456789':
            flags.add("text")
            continue
        v=t.split()
        if len(v)!=9:raise ValueError("Malformed numeric row")
        if "," in v[0] and v[0].startswith('"'):
            assert re.fullmatch(r'"\d+,\d\d\d\.\d+"',v[0])
            flags.add("comma");v[0]=v[0].replace(",","").strip('"')
        rows.append(v)
    v=np.asarray(rows,float)
    assert np.isfinite(v).all() and len(v)>0
    f=v[:,0]*{"hz":1.,"khz":1.e3,"mhz":1.e6,"ghz":1.e9}[h[0]]
    active=f>0
    assert np.all(np.diff(f[active])>0)
    x,y=v[:,1::2],v[:,2::2]
    if h[2]=="ri":s=x+1j*y
    else:s=(x if h[2]=="ma" else 10**(x/20))*np.exp(1j*np.deg2rad(y))
    assert np.isfinite(s).all()
    return f[active],s[active][:,[0,2,1,3]].reshape(-1,2,2),dict(mode=h[2],flags=sorted(flags),skipped_nonpositive=int(np.sum(~active)))
def files(mode):
    if mode=="dev":
        import passcheck as pc
        for key in ["mono","wire","cap","S_shunt"]:
            with zipfile.ZipFile(cache/(key+".zip")) as z:
                for n in sorted(z.namelist()):
                    if n in pc.pilot.get(key,[]) or n=="L-14C1N2_SER.s2p":continue
                    p=pc.parse(z.read(n))
                    if isinstance(p,str):continue
                    ok,_=pc.decode(p,"lexical")
                    if not np.any(ok):continue
                    yield "dev",key+"/"+n,z.read(n),ok
    else:
        zpath=cache/"onwafer.zip"
        assert hashlib.sha256(zpath.read_bytes()).hexdigest()=="cc60416c8c9f69e49783a8c6d669ccbc6bbeacde9644163f0f6b743a48d7d4cf"
        with zipfile.ZipFile(zpath) as z:
            names=sorted(n for n in z.namelist() if n.lower().endswith(".s2p"))
            assert len(names)==121 and sum("Main Results" in n for n in names)==20
            for n in names:yield ("wafer_main" if "Main Results" in n else "wafer_repeat"),n,z.read(n),None
        for name,url in csv.reader((base/"new_sources.csv").open()):
            f=cache/name
            yield "new_series",name,(f.read_bytes() if f.exists() else None),None
def analyze(f,S,meta):
    stat=Counter();examples=[]
    a,b,P,Q=r.basis(S)
    active=a>1+1e-10
    stat.update(total=len(S),violations=int(sum(active)),borderline=int(np.sum((a>1)&~active)),symmetric=int(np.sum((S[:,0,0]==S[:,1,1])&(S[:,0,1]==S[:,1,0]))))
    if not np.any(active):return dict(stat),{},[]
    A=tuple(t[active] for t in (a,b,P,Q))
    a,b,P,Q=A;f=f[active];S=S[active]
    cells={}
    for load,g in LOADS:
        C=r.extrema(*A,g,10.)
        r.check(S,A,C,g,10.)
        k,l,F=r.criterion(P,Q,g,10.)
        # Include the stationary interior point of the real-axis restriction.
        x0=np.maximum(-1,b-(a-1));x1=np.minimum(1,b+(a-1))
        zaxis=np.clip(-l.real/np.where(k!=0,k,1.),x0,x1)
        w=[b/a,np.minimum(1,b)]
        vals=np.asarray([F(z) for z in w])
        allaxis=np.asarray([*vals,F(x0),F(x1),F(zaxis)])
        extra=[*allaxis]
        x=np.clip((1+(b-a+1)*(b+a-1))/(2*np.where(b==0,1,b)),-1,1)
        for t in (1,-1):
            z=x+t*1j*np.sqrt((1-x)*(1+x))
            extra.append(np.where(abs(z-b)<=a-1+r.BAND,F(z),np.nan))
        mixed=lambda v:(np.nanmin(v,axis=0)<-r.E)&(np.nanmax(v,axis=0)>r.E)
        axis=mixed(allaxis)
        shortcut=mixed(extra)|C["corners"]
        flags={"passes":C["cls"]==1,"fails":C["cls"]==-1,"ambiguous":C["cls"]==0,"margin":C["cls"]==9,
               "conventional":C["conventional"],"axis":axis,"corners":shortcut,"stable_disk":C["relaxed"]}
        assert np.all(~shortcut|flags["ambiguous"])
        samepass=np.max(vals,axis=0)<-r.E;samefail=np.min(vals,axis=0)>r.E
        flags.update(hidden=(flags["ambiguous"]&(samepass|samefail)),hidden_pass=flags["ambiguous"]&samepass,
                     beyond_corners=flags["ambiguous"]&~shortcut,
                     stable_beyond_disk=(flags["passes"]|flags["fails"])&~C["relaxed"],
                     extra=(~flags["margin"])&~(shortcut|C["relaxed"]))
        assert np.array_equal(flags["extra"],flags["beyond_corners"]|flags["stable_beyond_disk"])
        cells[str(load)]={k:int(np.sum(v)) for k,v in flags.items()}
        stat.update(cells[str(load)])
        if np.any(flags["hidden"]):
            db=lambda z:-20*np.log10(np.maximum(abs(r.loaded(P+z[:,None,None]*Q,g)),1e-100))
            vv=np.stack([db(z) for z in (*w,C["zlo"],C["zhi"])],axis=1)
            merit=np.min(abs(vv-10),axis=1)
            for pick in ["hidden_pass","hidden","beyond_corners"]:
                if not np.any(flags[pick]):continue
                j=np.argmax(np.where(flags[pick],merit,-1))
                examples.append(dict(case=pick,hz=float(f[j]),load=load,scale_clip_lo_hi_db=vv[j].tolist(),
                                     distance=float(a[j]-1),minimum_db_margin=float(merit[j])))
    return dict(stat),cells,examples
def score(mode):
    t=time.process_time()
    seen=set();tot={};files_pos={};by_load={};best={}
    with open("return_"+mode+".jsonl","x") as out:
        for group,name,raw,ok in files(mode):
            m=tot.setdefault(group,Counter());m.update(files=1)
            record=dict(group=group,name=name)
            try:
                if raw is None:raise FileNotFoundError("unavailable")
                f,S,meta=read(raw)
                if ok is not None:f,S=f[ok],S[ok]
            except Exception as e:
                m.update(errors=1)
                record["error"]=type(e).__name__+" "+str(e)
                print("ERR",group,name,record["error"])
            else:
                h=hashlib.sha256(np.column_stack([f,S.reshape(-1,4).real,S.reshape(-1,4).imag]).astype("<f8").tobytes()).hexdigest()
                dup=h in seen
                seen.add(h)
                m.update(duplicates=int(dup))
                c,cells,examples=analyze(f,S,meta)
                record.update(sha256=hashlib.sha256(raw).hexdigest(),duplicate=dup,meta=meta,counts=c,cells=cells,examples=examples)
                m.update(c)
                if not dup:files_pos.setdefault(group,Counter()).update({k:1 for k,v in c.items() if v>0})
                for k,v in cells.items():by_load.setdefault(group+" "+k,Counter()).update(v)
                for ex in examples:
                    k=group+" "+ex["case"]
                    if k not in best or ex["minimum_db_margin"]>best[k]["minimum_db_margin"]:best[k]=dict(name=name,**ex)
            print(json.dumps(record,separators=(",",":"),allow_nan=False),file=out)
    print("counts",json.dumps(tot));print("files",json.dumps(files_pos));print("loads",json.dumps(by_load));print("examples",json.dumps(best))
    print("CPU",round(time.process_time()-t,3))
    if mode=="dev":
        assert (tot["dev"]["total"],tot["dev"]["violations"])==(311979,177258)
        assert [by_load["dev "+str(load)]["conventional"] for load,g in LOADS]==[4616,764,2206]
if __name__=="__main__":
    assert __debug__ and sys.argv[1:] in (["held"],["dev"])
    score(sys.argv[1])
