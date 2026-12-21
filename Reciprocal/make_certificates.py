"""Assemble the small licensed excerpt and rationally checkable sensitivity certificates."""
from search_ball import *
from pathlib import Path
import math,zipfile,hashlib,json
def rawrow(z,n,i):
    raw=z.read(n)
    rows=[s.split("!")[0].split() for s in raw.decode().splitlines() if s.strip() and s[0]not in "!#"]
    return dict(member=n,sha256=hashlib.sha256(raw).hexdigest(),row=rows[i])
def rationalize(W):
    Y=average(W)*(1-2e-9)
    return [[format(x.real,".17g"),format(x.imag,".17g")]for x in Y.ravel()]
def make():
    root=Path(__file__).parent
    known=json.loads((root/"ball_pair.json").read_text())
    out=dict(authors=known["authors"],source=known["source"],license=known["license"],
        changes="Twenty-two raw numeric rows from measured through devices and computed sensitivity certificates. Each row is Hz then real and imaginary pairs in S11,S21,S12,S22 order. Derived candidate matrices use S11,S12,S21,S22 order.",
        archive_sha256="cc60416c8c9f69e49783a8c6d669ccbc6bbeacde9644163f0f6b743a48d7d4cf",
        download="https://zenodo.org/api/records/22658069/files/data.zip/content",cases=[])
    with zipfile.ZipFile(root/"cache/onwafer.zip")as z:
        for record in known["examples"].values():
            name=record["name"];i=record["index"];hz=record["hz"]
            one=sorted(n for n in z.namelist()if n.startswith(name.split("_P2_")[0]+"_P1_RA_"))
            assert len(one)==10
            rows=[rawrow(z,n,i)for n in one+[name]]
            assert all(float(r["row"][0])==hz for r in rows)
            load=record["load"];g=(load-50)/(load+50)
            M=np.asarray(record["S"]);S=M[:,:,0]+1j*M[:,:,1]
            idx,L,H,T=backwards(S[None],g,.1)
            assert len(idx)==1 and np.isfinite(H[0])
            cases=dict(rows=rows,positive_index=i,load=load,
                    repeat_lower=format(math.floor(record["delta"]*1e8)/1e8,".8f"),
                    repeat_upper=format(math.ceil(record["delta"]*1e8)/1e8,".8f"),
                    lower=format(math.floor(L[0]*1e6)/1e6,".6f"),
                    upper=format(math.ceil(H[0]*1e6)/1e6,".6f"),
                    first=rationalize(nearest(S)[0]),second=rationalize(T[0]))
            v=np.asarray(record["other"])
            cases["illustration"]=rationalize(v[:,:,0]+1j*v[:,:,1])
            out["cases"].append(cases)
    with open("certificates.json","x")as f:json.dump(out,f,indent=2,allow_nan=False)
if __name__=="__main__":make()
