"""Reconstruct the direction-resolved return, common overlap, and finite dispersion."""
from links import *
from scipy.linalg import expm
from scipy.special import ive
from scipy.linalg import eigh
from numpy.polynomial import Chebyshev,Polynomial
from fractions import Fraction
theta=np.arccos(1/3)
g=theta/(2*np.pi)
beta=np.kron(pa[2],np.eye(2))
J=-A.T@V@A/4
K=[-2*A.T@(n[i]-n[5-i])@A for i in range(3)]
print('phase, shortest gain, matched allocation',theta,g,(1+1/(6*g))/3)
H=D+g*V
U=expm(-.5j*np.pi*(H-2*I))
print('synchronized spectrum residual',np.linalg.norm(E.T@U@E-np.diag(np.exp(1j*np.array([theta]*3+[-theta]*3+[pi]*2)))))
worst=0
rng=np.random.default_rng(49821)
for _ in range(100):
    p=rng.normal(size=3)
    b=rng.uniform(-pi,pi)
    w=expm(-1j*sum(u*a for u,a in zip(p,K)))@expm(1j*b*J)
    L=G.conj().T@np.kron(w,np.eye(2))@G
    c=np.mean(np.cos(p))
    M=(c*I4+1j*sum(u*a for u,a in zip(np.sin(p),alpha))/3)@expm(1j*b*beta)
    ReL=.5*(L+L.conj().T)
    worst=max(worst,np.linalg.norm(L-M),np.linalg.norm(ReL-c*np.cos(b)*I4))
    # one two-copy swap and reflection
    W0=np.kron(w,np.eye(2))
    S=np.block([[np.zeros_like(W0),W0],[W0.conj().T,np.zeros_like(W0)]])
    G0=np.vstack((G,G))/np.sqrt(2)
    walk=S@(2*G0@G0.conj().T-np.eye(24))
    worst=max(worst,np.linalg.norm(walk.conj().T@walk-np.eye(24)),np.linalg.norm(walk@walk@G0+G0-2*c*np.cos(b)*walk@G0))
print('max walk error',worst)
assert worst<1.e-12
# Two opposite kicks, with projection between them
worst=0
for t in np.linspace(0,np.pi,101):
    a,b=np.cos(t/2),np.sin(t/2)
    for i in range(3):
        Y=read(np.exp(-1j*t*T[5-i]))@read(np.exp(1j*t*T[i]))
        Y0=a*a*((a*a+b*b/12)*I4+1j*(a*b/3)*alpha[i])
        worst=max(worst,np.linalg.norm(Y-Y0))
t=2*np.arctan(np.sqrt(12))
x=read(np.exp(-1j*t*T[5]))@read(np.exp(1j*t*T[0]))
pr=np.trace(x.conj().T@x).real/4
print('max two-kick residual',worst,'success',pr,'amplification rounds',ceil((pi/np.arcsin(np.sqrt(pr))-2)/4))
assert worst<1e-12 and abs(pr-16/(3*169**2))<1e-14
assert np.linalg.norm(x/np.sqrt(pr)-expm(1j*alpha[0]*pi/6))<1.e-12
# comparison of four-link shape impulse with its projected block via echo
P0=E[odd]@E[odd].T
f=expm(1j*pi/3*cut(D));z=expm(1j*pi/6*cut(V))
w=f@z@f.conj().T@z.conj().T
gains=np.array([64,33,65,65,33,64])/324
raw=-2*cut(n[0]-n[5])
avg=sum(b*a.conj().T@raw@a for b,a in zip(gains,[np.linalg.matrix_power(w,i) for i in range(6)]))
print('raw and averaged generator leakage',*(np.linalg.norm((np.eye(32)-P0)@a@P0) for a in (raw,avg)))
assert np.linalg.norm((np.eye(32)-P0)@avg@P0)<1e-12
# 3 distinct phases, three unrelated positive return laws
mm=np.array([.28,.93,1.39])
def fgen(c,k):
    return .8*np.exp(-.8*(1-c*np.cos(k*mm[0])))+1.1/(2-c*np.cos(k*mm[1]))**3+.9*np.exp(-2*(1-c*np.cos(k*mm[2])))
s=1.e-3
b=np.array([(fgen(-2*s,k)-8*fgen(-s,k)+8*fgen(s,k)-fgen(2*s,k))/(12*s) for k in range(7)])
b=b/b[0]
# x^n in a Chebyshev basis
mom=np.array([Polynomial.basis(k).convert(kind=Chebyshev).coef@b[:k+1] for k in range(7)])
h=np.add.outer(np.arange(3),np.arange(3))
x=eigh(mom[h+1],mom[h],eigvals_only=True)[::-1]
a=np.linalg.solve(x**np.arange(3)[:,None],mom[:3])
print('recovered phases',np.arccos(x),'max error',max(abs(np.arccos(x)-mm)),'order six residual',abs(a@np.cos(6*np.arccos(x))-b[6]))
assert max(abs(np.arccos(x)-mm))<1e-7
# fixed hopping variant of mixed derivative at seven different circumferences
n0=np.arange(2,11)
kappa=1.27;tau=np.array([.31,.78,1.82])
z=kappa*tau
W=lambda n,x:np.exp(-x*mm**2*tau)*ive(n[:,None],z)
B=lambda n,x:W(n,x).sum(1)
diff=lambda u:(B(n0-1,u)-B(n0+1,u))/(2*n0)
err=max(abs(-kappa*(diff(1+s)-diff(1-s))/(2*s)-W(n0,1)@mm**2))
print('finite-circle derivative error at step',s,err)
assert err<1e-6
# earlier count and exact new detunings
def c(k):return sum(comb(k,j)**2*comb(2*j,j) for j in range(k+1))
for N in [2,3,4,8,32,128]:
    R=Fraction(c(N),c(N-1))-3
    R/=Fraction(c(N+1),c(N))-3
    gap=acos(sqrt(float(R)))
    print('N, theta_N, detuning, N*theta_N',N,gap,gap/(2*pi),N*gap)
