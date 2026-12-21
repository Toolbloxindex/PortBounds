from referee import *
def singular(D,G,H,R,phi):
    r=len(D);l=len(H)
    A=np.hstack([D,np.zeros((r,l))])
    F=np.block([[G,H],[R,np.zeros((len(R),l))]])
    c=np.trace(D).real-1;h=np.trace(H).real
    pred=np.trace(G@inverse(D)@adj(G)).real+phi
    print("SINGULAR",r,l,len(R),"coefficient_twice",pred)
    for t in [.1,.05,.025,.0125,.00625]:
        X,a,b,n=iterate(A,t*F,1.e-10,80000)
        err=2*(b-c-h*t)/t**2-pred
        print("   radius",t,"iterations",n,"gap",b-a,"coefficient diff",err)
        assert b-a<1e-8
        if t==.00625:assert abs(err)<.05*max(1,pred)
def test():
    singular(np.array([[1.2]]),np.array([[.4]]),np.array([[.2]]),np.zeros((0,1)),0.)
    D=np.diag([.8,.64,.22])
    rng=np.random.default_rng(20261221)
    for complex_ in [False,True]:
        Z=rng.normal(size=(3,2))
        if complex_:Z=Z+1j*rng.normal(size=Z.shape)
        J=np.linalg.qr(Z)[0]
        F=np.diag([2.,.35])@adj(J)
        E,phi=two_case(D,J,adj(F@J)@(F@J),np.trace(D)-1)
        G=np.array([[.37,.19,.04],[.15,-.21,.06]])
        if complex_:G=G+1j*G[:,::-1]
        singular(D,G,np.diag([.49,.12]),F,phi)
        singular(D,G,np.diag([.49,.12]),np.zeros((0,3)),0)
if __name__=="__main__":
    assert __debug__
    t=time.process_time();test();print("PASS CPU",time.process_time()-t)
