from search_ball import *
from score_avx import batches
import time,sys
def independent_norm(Z):
    a,b,c,d=Z[:,0,0],Z[:,0,1],Z[:,1,0],Z[:,1,1]
    p=abs(a)**2+abs(c)**2;q=abs(b)**2+abs(d)**2
    cross=a.conj()*b+c.conj()*d
    return np.sqrt((p+q+np.hypot(p-q,2*abs(cross)))/2)
def side_direct(X,g):
    v=X[:,0,0]-g*(X[:,0,0]*X[:,1,1]-X[:,0,1]*X[:,1,0])
    h=1-g*X[:,1,1]
    return (abs(v)**2-.1*abs(h)**2)/abs(h)**2
def lower_reasons(S,g,L):
    # Direct two-by-two determinant, independent of the scalar-disk approach.
    a,b,c,d=S[:,0,0],S[:,0,1],S[:,1,0],S[:,1,1]
    t=.5*abs(b-c);q=(b+c)*.5
    R=L**2-t**2
    sym=S.copy();sym[:,0,1]=sym[:,1,0]=q
    norm_floor=np.maximum(independent_norm(S)-1,np.hypot(np.maximum(0,independent_norm(sym)-1),t))
    if g==0:
        determinant=(abs(a)-np.sqrt(.1))**2-R
        valid=determinant>1e-14
    else:
        v=1/g-d;P=abs(v)**2-R
        C=P*np.conj(a)+v*np.conj(q*q)
        B=P*(.1+abs(a)**2)+abs(q)**4+2*(v*a*np.conj(q*q)).real-R*(2*abs(q)**2+abs(v)**2)+R**2
        determinant=B-2*np.sqrt(.1)*abs(C)
        valid=(determinant>1e-13)&(P>0)
    return valid,norm_floor>L+1e-12
def check_avx():
    t=time.process_time()
    family,name,f,S,delta=batches("avx")
    for load,g in [(25,-1/3),(50,0.),(100,1/3)]:
        with np.load(f"avx_reverse_{load}.npz")as arr:i,L,U=arr["idx"],arr["lower"],arr["upper"]
        ii,l,u,Y=backwards(S,g)
        assert np.array_equal(ii,i)
        assert np.allclose(l,L,atol=1e-11,rtol=0.) and np.allclose(u,U,atol=1e-11,rtol=0.)
        ok=np.isfinite(u)
        Z=S[i]
        X=nearest(Z)[0]
        direct,prior=lower_reasons(Z,g,L)
        print(load,"lower_n",len(L),"determinant",sum(direct),"simple",sum(prior),"neither",sum(~(direct|prior)))
        for W in [X[ok],Y[ok]]:
            assert np.max(abs(W[:,0,1]-W[:,1,0]))<1e-10
            assert np.max(independent_norm(W))<=1+1e-10
            assert np.max(independent_norm(W-Z[ok])-U[ok])<0
        assert np.all(side_direct(X[ok],g)*side_direct(Y[ok],g)<0)
        print(load,"upper_n",sum(ok),"width_1e-4",sum(u-l<1e-4),"width_1e-5",sum(u-l<1e-5))
    print("PASS CPU",time.process_time()-t)
if __name__=="__main__":
    assert __debug__
    check_avx()
