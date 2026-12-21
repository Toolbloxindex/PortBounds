from ball_witness import *
from ball import screen
from score_ball import collect
import score_return as sr
from collections import Counter,defaultdict
import time,sys,json
def ser(x):return np.stack([x.real,x.imag],axis=-1).tolist()
def sample():
    t=time.process_time();roll=defaultdict(Counter);gains=Counter();best={}
    for name,f,one,two,delta,Q,pairs in collect():
        port1={n:S for n,g,S in one}
        for load,g in sr.LOADS:
            summary=Counter();groups=set()
            for n,fr,S in two:
                orig,meta=screen(S,delta,g)
                idx=np.flatnonzero(orig["unresolved"])
                if not len(idx):continue
                Z=S[idx];D=delta[idx]
                proved,simple,found,X,Y,h,r=scan(Z,g,D)
                gain=found&~simple
                groups.update(idx[gain])
                summary.update(n=len(idx),simple=int(sum(simple)),target=int(sum(found)),total=int(sum(proved)),
                           gain=int(sum(gain)),remain=int(sum(~proved)))
                for j in np.flatnonzero(gain):
                    u=int(idx[j]);p,q=pairs[u]
                    lx,ly=abs(loaded(X[j:j+1],g)[0]),abs(loaded(Y[j:j+1],g)[0])
                    key=str(load)
                    margin=float(min(abs(lx-LEVEL),abs(ly-LEVEL)))
                    if key in best and best[key]["margin"]>=margin:continue
                    best[key]=dict(name=n,port1_pair=[p,q],index=u,hz=float(f[u]),load=load,margin=margin,delta=D[j],
                                  p=ser(port1[p][u]),q=ser(port1[q][u]),S=ser(Z[j]),nearest=ser(X[j]),other=ser(Y[j]),
                                  db_nearest=-20*np.log10(lx),db_other=-20*np.log10(ly),
                                  disk_center=ser(h[j]),disk_radius=float(r[j]))
            summary.update(groups=len(groups))
            roll[load].update(summary)
            print(name,load,dict(summary))
            gains[name]+=summary["gain"]
    for k,c in sorted(roll.items()):print("load",k,dict(c))
    print("total",dict(sum(roll.values(),Counter())),"bands",dict(gains))
    print("CPU",round(time.process_time()-t,3))
    data=dict(authors="Liam Ausden, Nick Ridler, Andrej Rumiantsev, Jon Martens and Xiaobang Shang",
            source="https://doi.org/10.5281/zenodo.22658069",license="https://creativecommons.org/licenses/by/4.0/",
            changes="Port 1 and port 2 excerpts rearranged in matrix order as real and imaginary pairs. Derived matrices and calculations added.",
            examples=best)
    with open("ball_pair.json","x")as out:json.dump(data,out,indent=2,allow_nan=False)
if __name__=="__main__":
    assert __debug__
    sample()
