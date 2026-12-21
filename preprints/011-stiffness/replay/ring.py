import numpy as np
N=13
k=np.arange(N)
L=np.diag(np.where(k%6==0,3.,2.)/5)
M=np.diag(np.full(N-1,np.sqrt(2.)/5),1)
L+=M+M.T
l,U=np.linalg.eigh(L)
c=np.cos(.25)
t=c-(1+c)/3+1j*(1-c)*np.sqrt(8)*l/3
f=np.ones(N)
g=c*f
h=c*c*f+(1-c*c)*(1+1j*np.sqrt(8)*l)/3
for n in range(3,385):
    f,g,h=g,h,t*h-t.conj()*g+f
R=((U*h)@U.T)[np.ix_([3,9],[0,6])]
H=R.conj().T@R
B=np.trace(H).real/2
z=H[0,1]
print('baseline, cos, sin',B,z.real,-z.imag)
print('phase maximum, Ps',-np.angle(z),B+abs(z),B-abs(z))
for a in np.pi*np.arange(4)/2:
    x=np.array([1.,np.exp(1j*a)])/np.sqrt(2.)
    print(a,np.linalg.norm(R@x)**2)
print(H)

# Independent three-register realization. No recurrence used in this test.
from scipy.linalg import block_diag
from scipy.optimize import brentq
from scipy.linalg import expm
I=np.eye(N)
assert abs(l).max()<1+1.e-12
D=(U*np.sqrt(np.maximum(0,1-l*l)))@U.T
S=np.block([[L,D],[D,-L]])
A=np.eye(2*N)/3+1j*np.sqrt(8)*S/3
sn=np.sin(.25)
Z=np.zeros_like(I)
W=block_diag(I,-A)@np.block([[c*I,-1j*sn*I,Z],[-1j*sn*I,c*I,Z],[Z,Z,I]])
assert np.linalg.norm(W.conj().T@W-np.eye(3*N))<1e-12
assert np.linalg.norm(np.linalg.matrix_power(W,384)[:N,:N]-(U*h)@U.T)<1e-11
assert abs(-2*z.imag-.020313672366588)<1e-11
assert np.linalg.norm(H-H.conj().T)<1e-13
assert 0<=np.linalg.eigvalsh(H)[0]<=np.linalg.eigvalsh(H)[-1]<=1

# Partial transpose in the normalized maximally entangled input.
bell=np.eye(2).ravel()/np.sqrt(2)
def partial(theta):
    K=np.diag(np.cos(theta)),np.array([[0,1],[1,0]])@np.diag(np.sin(theta))
    a=np.array([np.kron(np.eye(2),m)@bell for m in K])
    return (a.T@a).reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
for t0,t1 in [(0.,0.),(.4,.2),(2.,1.3),(.7,3.8),(np.pi/4,np.pi/4)]:
    T=partial([t0,t1])
    r=1-np.sin(t0)**2-np.sin(t1)**2
    assert np.linalg.norm(T-partial([t0,t1+2*np.pi]))<1e-14
    np.testing.assert_allclose(np.linalg.eigvalsh(T),np.sort([1,1,r,-r])/2,atol=1e-14)

# Repeated binary discrimination.
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])
d=brentq(lambda d:np.tan(np.pi*d)/d-np.tan(2*np.pi/d),8.,8.49999)
x=1/np.sqrt(d*d-1)
w=2*np.pi/np.sqrt(1+x*x)
t=w+np.pi/x
u=expm(-1j*x*w*X/2)[:,0]
v=u.conj()
V=expm(1j*t*x*X)@expm(-1j*t*(x*X+Z))
s=np.sin(x*w)
D=s*np.cos(x*w)*abs(np.sin(np.pi*d))*np.sqrt(1-d**-2)
assert abs(abs(v.conj()@V@v)-1)<1e-13
assert abs(.5*np.sqrt(1-abs(u.conj()@V@u)**2)-D)<1e-13
orientation=D/(1+D)
for _ in range(2000):
    orientation=s*(3*orientation-orientation**3)/2
assert abs(orientation-np.sqrt(3-2/s))<1e-12
print('d, gain, advantage, asymptotic gap',d,s,D,D*orientation)
