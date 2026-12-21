"""Independent per-frequency polar interval checks on symmetric 50-ohm MA Touchstone samples."""
from pathlib import Path
import numpy as np,zipfile,math,time,json,re
from decimal import Decimal
from collections import Counter
ROOT=Path(__file__).resolve().parent
cache=ROOT/"cache"
pilot={
    "mono":["L-14C1N0_SER.s2p","L-14C1N2_SNT.s2p","L-14C1N5_SNT.s2p","L-15C22N_SNT.s2p"],
    "cap":["R05L1R0_SER.s2p","R05L1R0_SNT.s2p"],
    "S_shunt":["R14S2R7_SNT.s2p","R07S130_SNT.s2p"]}
EPS=1e-10
EDGE=1.-1.e-6
def parse(raw):
    rows=[];units=[];fr=[]
    for ln in raw.decode("latin1").splitlines():
        s=ln.split("!")[0].strip()
        if not s:continue
        if s.startswith("#"):
            h=s.lower().split()
            if h[2:]!=["s","ma","r","50"]:return "format"
            factor={"hz":1.,"ghz":1.e9,"mhz":1.e6}[h[1]]
            continue
        if s[0] not in '"-.+0123456789':continue
        fields=s.split()
        if len(fields)!=9:return "incomplete"
        f=float(fields[0].strip('"').replace(",",""))*factor
        if f<=0:continue
        row=[Decimal(x) for x in fields[1:]]
        rows.append(list(map(float,row)))
        units.append([.5*10.**x.as_tuple().exponent for x in row])
        fr.append(f)
    v=np.asarray(rows)
    assert np.isfinite(v).all() and len(v)>0 and np.all(np.diff(fr)>0)
    return np.array(fr),v,np.array(units)
def decode(p,precision):
    f,v,e=p
    u=e.copy()
    if precision=="fixed":
        u[:,::2]=np.min(e[:,::2]);u[:,1::2]=np.min(e[:,1::2])
    if precision not in ("fixed","lexical"):raise KeyError(precision)
    ok=np.all(v[:,::2]>=0,axis=1)
    for i,j in [(0,6),(1,7),(2,4),(3,5)]:
        ok&=(v[:,i]==v[:,j])&(u[:,i]==u[:,j])
    a,A,b,B=v[ok,:4].T
    da,dA,db,dB=u[ok,:4].T
    return ok,(a,np.deg2rad(A),b,np.deg2rad(B),da,np.deg2rad(dA),db,np.deg2rad(dB))
def pol(r,phi):return r*np.exp(1j*phi)
def norm(x,y):return np.maximum(abs(x+y),abs(x-y))
def power(q,t):
    a,A,b,B,da,dA,db,dB=q
    l=np.maximum(0,a-da*t);m=np.maximum(0,b-db*t)
    distance=abs((A-B)%np.pi-np.pi/2)
    g=np.sin(np.maximum(0,distance-t*(dA+dB)))
    return l*l+m*m+2*l*m*g
def exact(q):
    a,A,b,B,da,dA,db,dB=q
    t0=np.zeros_like(a);t1=np.full_like(a,EDGE)
    for _ in range(32):
        t=(t0+t1)*.5
        over=power(q,t)>(1-1.e-12)**2
        t0=np.where(over,t,t0);t1=np.where(over,t1,t)
    inc=t1*(dA+dB)
    delta=np.clip(np.pi/2-(A-B)%np.pi,-inc,inc)
    P=A+delta*(dA/(dA+dB));Q=B-delta*(dB/(dA+dB))
    l=np.maximum(0,a-da*t1);m=np.maximum(0,b-db*t1)
    return l,P,m,Q,t1
def clip(x,y):
    p=x+y;q=x-y
    p/=np.maximum(1,abs(p)/(1-1.e-12));q/=np.maximum(1,abs(q)/(1-1.e-12))
    return (p+q)*.5,(p-q)*.5
def wrap(phi):return np.arctan2(np.sin(phi),np.cos(phi))
def project(z,a,A,da,dA):
    angle=np.clip(wrap(np.angle(z)-A),-EDGE*dA,EDGE*dA)+A
    radius=np.clip((z*np.exp(-1j*angle)).real,np.maximum(0,a-EDGE*da),a+EDGE*da)
    return pol(radius,angle)
def legal(z,a,A,da,dA):
    return (abs(abs(z)-a)<da)&((abs(wrap(np.angle(z)-A))<dA)|(abs(z)==0))
def baselines(q):
    a,A,b,B,da,dA,db,dB=q
    x=pol(a,A);y=pol(b,B);m=norm(x,y)
    def fits(u,v):
        return (norm(u,v)<=1+1e-14)&legal(u,a,A,da,dA)&legal(v,b,B,db,dB)
    scale=np.maximum(1,m/(1-1e-12))
    res={"strict":m>1+EPS,"threshold_001":m>1.001,"threshold_005":m>1.005,"threshold_01":m>1.01}
    res["scale"]=fits(x/scale,y/scale)
    u,v=clip(x,y)
    res["clip"]=fits(u,v)
    for k in range(21):
        u=project(u,a,A,da,dA);v=project(v,b,B,db,dB)
        if k in [0,4,20]:res["projection"+str(k+1)]=fits(u,v)
        u,v=clip(u,v)
    l=np.maximum(0,a-da);h=np.maximum(0,b-db)
    w=pol(np.maximum(0,a-EDGE*da),A);z=pol(np.maximum(0,b-EDGE*db),B)
    res["shrink"]=fits(w,z)
    res["col"]=l*l+h*h>(1+EPS)**2
    radius=lambda r,d,p:np.sqrt(d*d+4*r*(r+d)*np.sin(.5*np.minimum(p,np.pi))**2)
    res["weyl"]=m-radius(a,da,dA)-radius(b,db,dB)>1+EPS
    def support(phi,r,theta,dr,dt):
        c=np.cos(np.minimum(np.pi,abs(wrap(theta-phi))+dt))
        return c*np.where(c>=0,np.maximum(0,r-dr),r+dr)
    bound=np.zeros_like(m)
    for s in [-1,1]:
        phi=np.angle(x+s*y)
        bound=np.maximum(bound,support(phi,a,A,da,dA)+support(phi,b,B+(np.pi if s<0 else 0),db,dB))
    res["tangent"]=bound>1+EPS
    res["lower"]=res["tangent"]|res["col"]|res["weyl"]
    res["construct"]=res["scale"]|res["clip"]|res["projection1"]|res["projection5"]|res["projection21"]|res["shrink"]
    return res
def study(p,precision):
    ok,q=decode(p,precision)
    b=baselines(q)
    over=b["strict"]
    impossible=power(q,1)>(1+EPS)**2
    possible=power(q,EDGE)<(1-EPS)**2
    l,A,m,B,t=exact(q)
    a,P,c,Q,da,dA,dc,dB=q
    wnorm=np.linalg.svd(np.stack([pol(l,A),pol(m,B),pol(m,B),pol(l,A)],axis=1).reshape(-1,2,2),compute_uv=False)[:,0]
    valid=(abs(l-a)<da)&(abs(m-c)<dc)&(abs(A-P)<dA)&(abs(B-Q)<dB)&(wnorm<=1+1e-14)
    compatible=possible&valid
    b.update(compatible=compatible,impossible=impossible,ambiguous=~(compatible|impossible),
             rescued=compatible&~b["construct"],beyond_lower=impossible&~b["lower"],
             beyond_svd=compatible&~(b["scale"]|b["clip"]),
             beyond_shrink=compatible&~b["shrink"],beyond_weyl=impossible&~b["weyl"],
             below_001=impossible&~b["threshold_001"],above_001=compatible&b["threshold_001"])
    assert not np.any(compatible&b["lower"]) and not np.any(impossible&b["construct"])
    counts=Counter({k:int(np.sum(over&v))for k,v in b.items()})
    counts.update(total=len(ok),eligible=int(np.sum(ok)),ineligible=int(np.sum(~ok)),failed_validation=int(np.sum(over&possible&~valid)))
    return counts,b,q,ok,(l,A,m,B,t)
if __name__=="__main__":
    for precision in ("lexical","fixed"):
        combined=Counter()
        for key,names in pilot.items():
            with zipfile.ZipFile(cache/(key+".zip")) as z:
                for n in names:
                    p=parse(z.read(n))
                    if isinstance(p,str):print(n,p);continue
                    c=study(p,precision)[0]
                    print(n,*[c[v] for v in ("eligible","strict","compatible","impossible","beyond_svd","beyond_weyl","rescued","beyond_lower")])
                    combined.update(c)
        print(precision,dict(combined))

