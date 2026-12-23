"""Local six-direction lifting and connection on a non-flat metric."""
import numpy as np
from itertools import product
I=np.eye(3)
directions=np.array([I[i]+s*I[j] for i,j in [(1,2),(2,0),(0,1)] for s in (1,-1)],int)
v=directions/np.sqrt(2)
def rows(s):
    assert s.shape[-1]==6
    d=s[...,::2]+s[...,1::2]
    yy=s[...,::2]-s[...,1::2]
    out=np.zeros(s.shape[:-1]+(3,3))
    for i in range(3):
        out[...,i,i]=d.sum(-1)/2-d[...,i]
        j,k=(i+1)%3,(i+2)%3
        out[...,j,k]=out[...,k,j]=yy[...,i]/2
    return out
class Grid:
    def __init__(self,N):
        self.N=N
        assert N%12==0
        q=np.pi/6
        self.c=[np.cos(j*q*(directions@directions.T)) for j in [1,2]]
        self.C=[(1-a)/(i+1)**2 for i,a in enumerate(self.c)]
        self.Z=(self.C[0]+self.C[1])[0].sum()
        self.inv=np.linalg.inv(self.C[0])
        self.M=self.C[1]@self.inv
    def test(self):
        k=2*np.pi/self.N*np.indices((self.N,)*3).reshape(3,-1).T
        d=np.cos(k@directions.T)
        A=(1+d)[:,:,None]*self.C[0]
        B=(2*d*d)[:,:,None]*self.C[1]
        J=A+B
        norms=np.linalg.svd(np.eye(6)-J@self.inv/4,compute_uv=False)
        full=np.linalg.svd(J/self.Z,compute_uv=False)
        print('wavevectors',len(k),'one-distance zeros',np.sum(np.linalg.svd(A,compute_uv=False)<1.e-12),'two-distance singular extremes',full.min(),full.max(),'iteration norm',norms.max())
        assert norms.max()<.95 and full.min()>.01
    def field(self,r):
        output=np.zeros_like(r)
        for i,d in enumerate(directions):
            for j in (1,2):
                for sign in (1,-1):
                    t=np.roll(r,sign*j*d,axis=(0,1,2))
                    output[...,i]+=((r-t)**2+2*(1-self.c[j-1][i])*r*t).sum(axis=-1)/j**2
        return output/(4*self.Z)
    def lift(self,target,log=True):
        shape=target.shape
        r=np.ones(shape)
        for k in range(400):
            err=target-self.field(r)
            if abs(err).max()<2.e-13:break
            r+=self.Z/4*err@self.inv
        if log:print('steps',k,'residual',abs(err).max(),'amplitude error vs 1',abs(r-1).max())
        assert abs(err).max()<2.e-13
        return r
def poly_connection():
    # Y_e=f(x)(cos(d_e.x),sin(d_e.x))/sqrt(2)
    hess=np.array([.12,-.04,.08])
    def frame(x):
        f=np.exp(x@np.diag(hess)@x/2)/np.sqrt(2)
        a=v@x
        c=np.cos(a)[:,None];s=np.sin(a)[:,None]
        J=f*np.vstack([c*(x*hess)-s*v,s*(x*hess)+c*v])
        lam,U=np.linalg.eigh(J.T@J)
        return J@((U/np.sqrt(lam))@U.T)
    def rotate(X,Y):
        u,d,r=np.linalg.svd(frame(Y).T@frame(X))
        return u@r
    expected=-hess[0]-hess[1]+3*hess[0]*hess[1]
    print('sectional curvature target',expected)
    last=1
    for h in (.16,.08,.04,.02,.01,.005):
        pts=h*np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,0]])
        prod=I
        for a,b in zip(pts,pts[1:]):prod=rotate(a,b)@prod
        obs=prod[1,0]/h**2
        print('width, curvature, error',h,obs,abs(expected-obs))
        assert np.linalg.norm(prod@prod.T-I)<1.e-12
        assert abs(obs-expected)<last
        last=abs(obs-expected)
    assert last<1e-5
if __name__=='__main__':
    N=12; g=Grid(N)
    print('shift spectrum',np.linalg.eigvalsh(g.M))
    g.test()
    Grid(24).test()
    t=2*np.pi/N*np.indices((N,)*3).transpose(1,2,3,0)
    rng=np.random.default_rng(52045)
    target=1+.0025*rng.uniform(-1,1,t.shape[:3]+(6,))
    g.lift(target)
    assert np.linalg.eigvalsh(rows(target)).min()>.98
    # pattern at the blind wavenumber of a single chord length
    t1=np.ones_like(target)
    t1[...,0]+=.014*np.cos(6*t[...,1])
    g.lift(t1)
    poly_connection()
