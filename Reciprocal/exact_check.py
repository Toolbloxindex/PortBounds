"""Independent exact arithmetic and verification of the licensed 200 GHz sample.
This script uses Python's standard library only. Run with assertions enabled.
"""
import json,math
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal as D, localcontext
def op(M):
    a,b,c,d=M
    u=abs(a)**2+abs(c)**2
    v=abs(b)**2+abs(d)**2
    r=abs(a.conjugate()*b+c.conjugate()*d)
    return math.sqrt((u+v+math.hypot(u-v,2*r))*.5)
def read(m):return tuple(complex(*v) for row in m for v in row)
def sub(m,n):return tuple(a-b for a,b in zip(m,n))
def loss(M,z):
    a,b,c,d=M;g=(z-50)/(z+50)
    return -20*math.log10(abs(a+b*c*g/(1-d*g)))
def lab():
    raw=json.loads((Path(__file__).parent/"example.json").read_text())
    assert raw["source_ohm"]==50 and raw["load_ohm"]==25 and raw["target_db"]==10
    A=read(raw["original"]);d=op(A)-1
    assert abs(raw["nearest_distance"]-d)<1e-10
    for name,p in raw["corrected"].items():
        X=read(p["X"]);dx=op(sub(A,X))
        assert op(X)<=1+1e-10 and abs(dx-d)<1e-10
        assert abs(dx-p["distance"])<1e-10 and abs(op(X)-p["sigma"])<1e-10
        assert abs(loss(X,25)-p["db25"])<1e-10 and abs(loss(X,50)-p["db50"])<1e-10
        assert (loss(X,25)>10)==(name!="high")
        assert loss(X,50)>10
        print(name,"norm",op(X),"distance",dx,"dB at 25 and 50 ohm",loss(X,25),loss(X,50))
    # With a matched load any spectrally nearest X differs in X11 by at most d.
    assert (abs(A[0])+d)**2<.1
    print("All 50-ohm completions clear by the direct entrywise distance bound.")
def example():
    a,b=F(11,10),F(9,20)
    d=a-1
    assert ((-a+b)/2,(-a-b)/2)==(F(-13,40),F(-31,40))
    p,q=b+d,b-d
    # In diagonal units, residual diagonal entries are d and -d f^2, so the
    # off-diagonal of R*R is eps*(d f + conjugate(f)*(-d f^2))=0 identically.
    assert b-p==-d and b-q==d and p-q==F(1,5)
    assert 0<q<p<1
    sq=[((x-1)/2)**2 for x in [p,b,q]]
    assert sq==[F(81,1600),F(121,1600),F(169,1600)]
    assert sq[0]<F(1,10)<sq[2]
    print("Exact fractions",*map(str,sq),"fixed output distance",str(p-q))
    # A branch-3 witness with a strict advantage over both standard lower bounds.
    # q=(h+iR,0,0), t real. c=4/5, R=3/5, h=9/10, t=1/10.
    c,R,h,t=F(4,5),F(3,5),F(9,10),F(1,10)
    assert c*c+R*R==1 and h>c and R*(h-c)<c*t
    # The unique candidate is (c+iR)I. Dual W has first column (h-c,t)/D
    # and second top entry (R/c)(h-c)/D, bottom chosen by orthogonality.
    d2=(h-c)**2+t*t
    v=(h-c)*R/c;u=-(h-c)*v/t
    assert v*v+u*u<=d2 and (h-c)*v+t*u==0
    assert ((h-c)**2+v*v)*c*c==(h-c)**2
    assert (h-c)*h+v*R+t*t-(h-c)/c==d2==F(1,50)
    with localcontext() as ctx:
        ctx.prec=96
        val=lambda x:D(x.numerator)/D(x.denominator)
        rho=val(h*h+R*R).sqrt()
        hnorm=val(h*h+(R+t)**2).sqrt()
        lo=max(hnorm-1,((rho-1)**2+val(t*t)).sqrt())
        assert val(d2).sqrt()-lo>D("0.001")
        print("Exact case 3 squared distance",str(d2),"excess over elementary bound",val(d2).sqrt()-lo)
        # 40-order perturbation of the exact matched-load decision.
        eps=D("1e-40")
        minimum=(D("0.01")+eps*eps).sqrt()
        assert minimum>D(".1")
        print("eps",eps,"minimum distance",minimum)
if __name__=="__main__":
    assert __debug__
    lab();example();print("PASS")
