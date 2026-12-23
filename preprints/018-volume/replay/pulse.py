"""Six third-order probes and a trace-coefficient rival. All data are simulated."""
import numpy as np
from itertools import combinations
I=np.eye(3)
U=np.array([(a+s*b)/np.sqrt(2) for a,b in combinations(I,2) for s in [1,-1]])
def measure(T):
    ans=[]
    for v in U:
        w=I[np.argmin(abs(v))]
        grad=np.outer(T@v,w)
        curl=np.array([grad[2,1]-grad[1,2],grad[0,2]-grad[2,0],grad[1,0]-grad[0,1]])
        ans.append(np.cross(w,v)@curl)
    return np.array(ans)
def reconstruct(x):
    a,b,c=x[::2]+x[1::2]
    r,s,t=(x[::2]-x[1::2])/2
    return np.array([[(a+b-c)/2,r,s],[r,(a+c-b)/2,t],[s,t,(b+c-a)/2]])
rng=np.random.default_rng(101)
errors=[]
for _ in range(256):
    R=rng.normal(size=(3,3)); T=R+R.T
    errors.append(np.linalg.norm(reconstruct(measure(T))-T))
for lam in [.2,.5,.8]:
    # Unit divergence of the shift. The gradient of the quadratic lapse vanishes here.
    dmetric=2*(2*lam-1)*I
    t=dmetric-np.trace(dmetric)*I/2
    np.testing.assert_allclose(measure(t),1-2*lam,atol=1.e-14)
    print('trace coefficient, six responses', lam,measure(t))
assert max(errors)<1.e-13
print('largest metric-density reconstruction error',max(errors))
# Eliminate two hidden modes. Compare a full third logarithmic derivative with the split.
for _ in range(50):
    A=rng.normal(size=(5,5)); A=A@A.T+np.eye(5)
    Z=np.linalg.eigvalsh(A)
    H=np.linalg.eigvalsh(A[3:,3:])
    z=.7
    nodes=z+.4*np.exp(2j*np.pi*np.arange(64)/64)
    vals=[]
    for y in nodes:
        L=A+y*np.eye(5)
        W=L[:3,:3]-L[:3,3:]@np.linalg.solve(L[3:,3:],L[3:,:3])
        vals.append(np.log(np.linalg.det(W)))
    assert np.max(np.abs(np.diff(np.imag(vals))))<np.pi
    delta=6*np.mean(np.asarray(vals)/(nodes-z)**3)
    np.testing.assert_allclose(delta/2+np.sum((H+z)**-3),np.sum((Z+z)**-3),atol=2.e-12)
print('third derivative split passed')
