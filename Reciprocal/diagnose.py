"""Evaluate one fixed-frequency point. No network, automatic file edits or band claims."""
from pathlib import Path
import argparse,json,math
from search_ball import outer,prepare,ordinary,propose,projected,longsearch,verify,backwards
from reciprocal import nearest,norm
from returns import loaded
import numpy as np
def decode():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix",help="JSON file with two rows [S11,S12], [S21,S22], each complex value a [real,imag] pair. Default uses the first licensed excerpt.")
    p.add_argument("--budget",type=float,default=None,help="Absolute operator error, e.g. .04")
    p.add_argument("--load",type=float,default=None,help="Real load at port 2 in ohms")
    opt=p.parse_args()
    if opt.matrix:
        raw=json.loads(Path(opt.matrix).read_text())
        data=np.asarray(raw,float)
        if data.shape!=(2,2,2) or not np.isfinite(data).all():p.error("expected a finite array of shape (2,2,2)")
        S=data[:,:,0]+1j*data[:,:,1]
        if opt.budget is None:p.error("provide a spectral error budget with --budget")
        load=50.;budget=opt.budget
    else:
        d=json.loads((Path(__file__).parent/"certificates.json").read_text())["cases"][0]
        row=d["rows"][-1]["row"]
        S=np.array([complex(float(row[i]),float(row[i+1])) for i in [1,5,3,7]]).reshape(2,2)
        load=d["load"];budget=float(d["repeat_lower"])
    if opt.load is not None:load=opt.load
    if opt.budget is not None:budget=opt.budget
    if not (math.isfinite(load) and load>0 and math.isfinite(budget) and budget>=0):p.error("positive finite load and nonnegative finite budget required")
    return S,load,budget
def matrix(M):return np.stack([M.real,M.imag],axis=-1).tolist()
def analyze(S,load,budget):
    g=(load-50.)/(load+50.)
    Z=S[None];D=np.array([budget])
    X,d,k=nearest(S)
    out=dict(reference_ohms=50.,load_ohms=load,budget=budget,target_db=10.,minimum_distance=float(d),
             nearest=matrix(X),scope="one frequency only, no calibration or broadband realizability assertion")
    if float(d)>budget+1e-8:
        out["decision"]="no compatible model"
    elif abs(float(d)-budget)<=1e-8:
        out["decision"]="feasibility near numerical boundary"
    else:
        u=abs(1-g*S[1,1])
        if u*u-(abs(g)*budget)**2<=.02:
            out["decision"]="outside numerical disk guard"
        else:
            c=outer(Z,g,D)
            out.update(outer_center=[float(c["h"][0].real),float(c["h"][0].imag)],outer_radius=float(c["r"][0]))
            if c["low"][0]:out["decision"]="all eligible models clear"
            elif c["high"][0]:out["decision"]="all eligible models fall short"
            else:
                sel,b=prepare(Z,g,D,c)
                out["decision"]="unresolved"
                if sel[0]:
                    for fn in (projected,propose,longsearch,ordinary):
                        Y=fn(b)
                        if verify(b,Y)[0]:
                            out.update(decision="both outcomes witnessed",alternative=matrix(Y[0]),
                                       magnitude_pair=[float(abs(loaded(M,g)[0]))for M in [X[None],Y]])
                            break
    if abs(g)<=.34:
        idx,l,u,W=backwards(Z,g,.10)
        if len(idx):
            out["ambiguity_lower"]=float(max(0,l[0]))
            if np.isfinite(u[0]):
                out["ambiguity_upper"]=float(u[0]);out["upper_witness"]=matrix(W[0])
    return out
if __name__=="__main__":
    assert __debug__
    print(json.dumps(analyze(*decode()),indent=2,allow_nan=False))
