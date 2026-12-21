from returns import *
import time
def verify():
    t=time.process_time()
    rng=np.random.default_rng(20261221)
    n=192
    def randunit():return np.linalg.qr(rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2)))[0]
    U,V=randunit(),randunit()
    sv=np.exp(rng.uniform(np.log(1.00001),np.log(3),size=(n,1)))
    sv=np.hstack([sv,sv*rng.random((n,1))])
    sv[:9]=[[1.25,1.25],[1.08,0],[1.2,1.2-1.e-10],[2.,0.],[2.5,.1],[1.04,.96],[1.02,1],[1.00000001,.75],[1.7,.74]]
    S=U@(sv[:,:,None]*V)
    A=basis(S);a,b,P,Q=A
    levels=[(0.,10.),(1/3,10.),(-1/3,10.),(.3-.55j,6.),(.81j,20.)]
    phases=np.exp(np.arange(8192)*(2j*np.pi/8192))
    hits=0;worst=0
    for g,db in levels:
        C=extrema(*A,g,db);check(S,A,C,g,db)
        for i in range(n):
            # For a dense independent sample use fresh points on both circles and
            # 2000 random interior points. Evaluate directly through the terminated input.
            d=a[i]-1
            r=np.r_[phases,b[i]+d*phases,np.sqrt(rng.random(2000))*np.exp(2j*np.pi*rng.random(2000))]
            v=r[(abs(r)<=1+1e-14)&(abs(r-b[i])<=d+1e-14)]
            w=np.r_[v,min(1,b[i])]
            X=P[i]+w[:,None,None]*Q[i]
            z=X[:,0,0]+g*X[:,0,1]*X[:,1,0]/(1-g*X[:,1,1])
            F=(abs(z)**2-10.**(-db/10))*abs(1-g*X[:,1,1])**2
            assert np.min(F)>=C["low"][i]-1e-10
            assert np.max(F)<=C["high"][i]+1e-10
            hard=np.min(F)<-1e-6 and np.max(F)>1e-6
            assert not hard or C["cls"][i]==0
            hits+=hard
            worst=max(worst,np.min(F)-C["low"][i],C["high"][i]-np.max(F))
    assert classify(np.diag([.30,1.3]),0.)[0]=="depends on choice"
    assert classify(np.diag([1.2,.30]),0.)[0]=="falls short"
    assert classify(np.diag([.05,1.02]),0.)[0]=="clears"
    assert classify(np.diag([.10,.99]),.2)[0]=="clears"
    print("PASS",n*len(levels),"analytic endpoint pairs and random disk checks",hits,"independent ambiguities, worst grid shortfall",worst,"CPU",time.process_time()-t)
if __name__=="__main__":verify()

