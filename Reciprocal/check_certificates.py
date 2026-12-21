"""Exact rational predicate replay, standard library only. Optional source ZIP check."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,itertools,json,math,sys,zipfile
def pair(a):return tuple(map(Q,a))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def scale(a,t):return a[0]*t,a[1]*t
def conj(a):return a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def sq(z):return z[0]*z[0]+z[1]*z[1]
def upper(M,t):
    # Positive semidefiniteness of t² I−M* M by distinct principal minors.
    a,b,c,d=M
    p=t*t-sq(a)-sq(c);q=t*t-sq(b)-sq(d)
    return p>=0 and q>=0 and p*q>=sq(add(mul(conj(a),b),mul(conj(c),d)))
def diff(M,N):return [sub(a,b)for a,b in zip(M,N)]
def response_sq(M,g):
    a,b,c,d=M
    return sq(sub(a,scale(sub(mul(a,d),mul(b,c)),g)))/sq(sub((Q(1),Q(0)),scale(d,g)))
def determinant(S,g,L):
    # If some reciprocal X within L has |Gamma|² = Q(1,10), then for
    # w=Gamma and u=(1,g X21/(1−g X22)), (diag(w,1/g)−A)u=(X−A)u.
    # Since X−A has norm ≤sqrt(R), it suffices to rule out sigma_min² ≤ R
    # on the entire scalar threshold circle. See BALL.md.
    a,b,c,d=S
    x=scale(add(b,c),Q(1,2))
    t=scale(sub(b,c),Q(1,2));R=L**2-sq(t)
    v=sub((1/g,Q(0)),d);P=sq(v)-R
    assert P>0
    q=mul(v,conj(mul(x,x)))
    C=add(scale(conj(a),P),q)
    B=P*(Q(1,10)+sq(a))+sq(x)**2+2*mul(a,q)[0]-R*(2*sq(x)+sq(v))+R*R
    assert B>0 and B*B>Q(2,5)*sq(C)
    return B*B-Q(2,5)*sq(C)
def sample(raw):
    return [pair(raw[j:j+2])for j in (1,5,3,7)]
def check(data,z=None):
    rows=data["rows"]
    assert len(rows)==11
    i=data["positive_index"]
    if z:
        for entry in rows:
            raw=z.read(entry["member"])
            assert hashlib.sha256(raw).hexdigest()==entry["sha256"]
            lines=raw.decode("ascii").splitlines()
            assert [r.lower().split()for r in lines if r.startswith("#")]==[["#","hz","s","ri","r","50.0"]]
            records=[r.split("!")[0].split()for r in lines if r.strip() and r[0]not in "#!"]
            assert records[i]==entry["row"]
        n=rows[-1]["member"]
        expected=sorted(k for k in z.namelist()if k.startswith(n.split("_P2_")[0]+"_P1_RA_"))
        assert expected==[p["member"]for p in rows[:-1]]
    assert len({r["row"][0]for r in rows})==1
    obs=[sample(a["row"])for a in rows]
    S=obs[-1];Hz=Q(rows[-1]["row"][0]);load=data["load"]
    g=Q(load-50,load+50)
    rl,ru=Q(data["repeat_lower"]),Q(data["repeat_upper"])
    tests=[diff(a,b)for a,b in itertools.combinations(obs[:-1],2)]
    assert len(tests)==45 and all(upper(v,ru) for v in tests) and not all(upper(v,rl)for v in tests)
    L,H=Q(data["lower"]),Q(data["upper"])
    assert 0<L<H<rl<ru
    gap=determinant(S,g,L)
    db=[]
    for k in ["first","second","illustration"]:
        W=list(map(pair,data[k]))
        assert W[1]==W[2]
        assert upper(W,Q(1))
        assert upper(diff(W,S),H if k!="illustration" else rl)
        val=response_sq(W,g)
        if k=="first":
            assert val>Q(1,10) and upper(diff(W,S),L)
        else:assert val<Q(1,10)
        db.append(-10*math.log10(float(val)))
    # All matched-load responses clear, even under the full unrounded repeat budget.
    assert sq(S[0])<Q(1,25) and ru<Q(1,10)
    print(float(Hz/10**9),"GHz",load,"ohm | opposite-model threshold in",data["lower"],data["upper"],
          "| repeat diameter in",data["repeat_lower"],data["repeat_upper"],"| losses dB",*[round(x,7)for x in db],
          "| squared determinant slack",float(gap))
def main():
    data=json.loads((Path(__file__).parent/"certificates.json").read_text())
    if sys.argv[1:]:
        assert len(sys.argv)==2
        f=Path(sys.argv[1])
        assert hashlib.sha256(f.read_bytes()).hexdigest()==data["archive_sha256"]
        with zipfile.ZipFile(f)as z:
            for d in data["cases"]:check(d,z)
        print("PASS exact decisions and archived source rows")
    else:
        for d in data["cases"]:check(d)
        print("PASS exact decisions using bundled numerical excerpts")
if __name__=="__main__":
    assert __debug__
    main()
