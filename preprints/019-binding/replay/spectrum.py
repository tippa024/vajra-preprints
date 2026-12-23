"""Cylindrical trace and two integrated responses. All test traces are simulated."""
import numpy as np
from scipy.integrate import quad
from scipy.special import k1
import mpmath as mp
import sympy as sp
from math import pi,log,sqrt,factorial
# General weights. Each row is (K, squared gap, charge, spectral duration).
# A +2 species uses two different durations, and one species is neutral.
data=np.array([[.5,.09,0,.20],[1,.5,-1,1.25],[.7,2.,2,.65],[.3,2.,2,1.81]])
K,m,q,t=data.T
m0=K*np.exp(-t*m)
invG=16*pi/3*sum(m0/t)
invA=32*pi/3*sum(q*q*m0)
print('direct inverse G and alpha',invG,invA)
def test(N):
    n=np.arange(1,N+1,dtype=float)[:,None]
    def sweep(y):
        L=np.exp(y)
        b=8*m0/t**2*np.exp(-(L*n)**2/(4*t))
        return L**2*np.sum(b),L**4*np.sum(b*(n*q)**2)
    obs1=quad(lambda y:sweep(y)[0],-38,4,epsabs=2e-11,epsrel=2e-13)[0]
    obs2=quad(lambda y:sweep(y)[1],-38,4,epsabs=2e-11,epsrel=2e-13)[0]
    h=np.sum(1/n**2)
    ans=np.array([pi*obs1/(3*h),pi*obs2/(6*h)])
    print('winding cutoff',N,'uncorrected fraction',6*h/pi**2,'max corrected abs error',abs(ans-[invG,invA]).max())
    assert np.allclose(ans,[invG,invA],atol=1e-9,rtol=0)
for n in (1,4,16,64,256): test(n)
# Four moment identities for a nondegenerate inverse-cube spectrum.
p=np.array([.2,.3,.5])
b=np.array([.6,1.3,3.1])
def sample_moments(b,p):
    ms=[1.]
    for n in range(1,7):
        def fn(L):return L**(2*n-1)*np.dot(p,b*L*k1(b*L))
        ms.append(quad(fn,0,np.inf,epsabs=1e-12,epsrel=2.e-13,limit=180)[0]/(2**(2*n-1)*factorial(n)*factorial(n-1)))
    return np.array(ms)
def unmix(ms):
    X=np.add.outer(np.arange(3),np.arange(3))
    J=ms[X];Y=ms[X+1]
    a=np.linalg.eigvals(np.linalg.solve(J,Y))
    assert (a>0).all() and np.isreal(a).all()
    a=np.sort(a)[::-1]
    pw=np.linalg.solve(a**np.arange(3)[:,None],ms[:3])
    return a**(-.5),pw,abs(pw@a**6-ms[6])/ms[6]
# Hold all rates constant. All squared masses are 3/16 of initial b^2.
masses=b*np.sqrt(3/16)
rates=b**2-masses**2
out=[]
for c in [1.,1.5]:
    bc=np.sqrt(rates+c**2*masses**2)
    pc=p*b**2/bc**2; pc/=sum(pc)
    ms=sample_moments(bc,pc)
    got,pw,err=unmix(ms)
    out.append(got)
    print('radial factor',c,'recovered scales',got,'weights',pw,'held moment relative error',err)
    assert max(abs(bc-got))<5e-9 and err<1e-9
inferred=np.sqrt((out[1]**2-out[0]**2)/(1.5**2-1))
print('inferred masses',inferred,'max abs error',max(abs(masses-inferred)))
assert max(abs(masses-inferred))<1e-8
# Same inference with nonaligned rates. Ensure the same ordering at the two settings.
r=np.array([.7,1.,4.])
out=[]
for c in [1.,1.5]:
    bc=np.sqrt(r+c**2*masses**2)
    pc=p*r**3/bc**2;pc/=sum(pc)
    got,pw,err=unmix(sample_moments(bc,pc))
    out.append(got)
print('nonaligned rates mass error',max(abs(np.sqrt((out[1]**2-out[0]**2)/1.25)-masses)))
assert max(abs(np.sqrt((out[1]**2-out[0]**2)/1.25)-masses))<1.e-7
# Symbolic common-response identities and numerical hierarchy
s=sp.symbols('s',positive=True)
l=sp.symbols('l0:3',positive=True)
c=sp.symbols('c0:3',positive=True)
a=sp.symbols('a0:3',positive=True)
F=[a[i]/(c[i]+s*l[i])**2 for i in range(3)]
r=[l[i]/(c[i]+s*l[i]) for i in range(3)]
for i in range(3):
    assert sp.simplify(F[i].diff(s)+2*F[i]*r[i])==0
    assert sp.simplify(F[i].diff(s,2)-6*F[i]*r[i]**2)==0
M,V=sp.symbols('M V',positive=True)
assert sp.cancel((2*s/3)*6*(M**2+V)/(-2*M)+2*s*M+2*s*V/M)==0
# NIST CODATA 2022, comparisons only.
massrat=np.array([1.,206.7682827,3477.23])
m=massrat*.00051099895069
G=6.70883e-39
inv=137.035999177
f=G*inv*np.mean(m**2)/4
b=m/np.sqrt(f)
weight=m**4/sum(m**4)
U=np.sum(weight/b**2);D=np.sum(weight/b**4)
print('log multiplier variance and upper bound',np.var(2*np.log(massrat)),pi*pi/6-1)
print('required common fraction f',f,'rates sqrt(s0) in GeV',b*np.sqrt(1-f))
print('radial curvature frequency',2*np.sqrt(f/U),'GeV')
print('trace weights',weight,'spread ratio',massrat[-1]**2)
print('normalization units',1.5*pi*inv,'nearest thirds-grid inverse alpha',round(9*1.5*pi*inv)*2/(27*pi))
assert np.isclose(4*D/U/(G*inv),1)
# Show ill-conditioning of the physical hierarchy, using high precision moments
mp.mp.dps=90
rat=[mp.mpf(z) for z in ('1','206.7682827','3477.23')]
mm=[sum(x**(4-2*n) for x in rat)/sum(x**4 for x in rat) for n in range(7)]
h=mp.matrix(3);hy=mp.matrix(3)
for i in range(3):
    for j in range(3):
        h[i,j]=mm[i+j];hy[i,j]=mm[i+j+1]
roots=mp.eig(mp.inverse(h)*hy,left=False,right=False)
found=sorted([1/mp.sqrt(mp.re(q)) for q in roots])
print('moment condition infinity',mp.nstr(mp.cond(h),12),'exact input reconstruction',[mp.nstr(x,14) for x in found])
assert max(abs(x-y) for x,y in zip(found,rat))<1.e-40
print('All spectral checks passed.')


# Copying profiles and the squared-angle sampler. No species-specific rates as inputs.
coef=[2*mp.mpf(4)**j/(mp.pi**2*j*j*mp.binomial(2*j,j)) for j in range(1,221)]
angles=[mp.pi*j/128 for j in range(65)]+[mp.acos(mp.mpf(1)/3)]
worst=mp.mpf(0)
for theta in angles:
    ph=mp.sin(theta/2)**2
    approx=mp.fsum([c*ph**(i+1) for i,c in enumerate(coef)])
    worst=max(worst,abs(approx-(theta/mp.pi)**2))
print('220-term squared-angle sampler, max abs error',mp.nstr(worst,7))
assert worst<mp.mpf(2)**(-221)
# Symbolic coefficient identity from differential equation
j=sp.symbols('j',positive=True,integer=True)
assert sp.simplify((2*j+2)*(2*j+1)*4*j**2*(j+1)**2/((j+1)**2*(2*j+2)*(2*j+1))-4*j**2)==0
kapp=sp.Rational(7,3)
ks=[sp.Rational(1,2),sp.Rational(4,3),sp.Rational(6,7)]
lams=[sp.Rational(2,3),sp.Rational(1,4),sp.Rational(11,3)]
u=sp.symbols('u',positive=True)
charges=[0,-1,2]
for i in [-1,0,1,2]:
    T=[k*(1+int(i==j)) for j,k in enumerate(ks)]
    ab=[kapp*l for l in lams]
    rate=[a+u*l for a,l in zip(ab,lams)]
    Bs=sum(2*k*a**3/b for k,a,b in zip(T,ab,rate))
    Fs=sum(k*a**3/(6*b**2) for k,a,b in zip(T,ab,rate))
    Es=sum(k*q**2*a**3/b**3 for k,q,a,b in zip(T,charges,ab,rate))
    assert sp.cancel(2*Fs*Fs.diff(u,2)-3*Fs.diff(u)**2)==0
    d=(kapp+u)/(kapp+1)
    for n,law in enumerate([Bs,Fs,Es],1):
        assert sp.cancel(law.subs(u,1)-law*d**n)==0
    f0=1/(1+kapp)
    P=[2*k*a**3/b/Bs for k,a,b in zip(T,ab,rate)]
    AA=sum(p/b for p,b in zip(P,rate))
    BB=sum(p*q**2/b**2 for p,q,b in zip(P,charges,rate))
    mr2=4*sum(k*l**2 for k,l in zip(T,lams))/sum(k*l for k,l in zip(T,lams))
    assert sp.cancel(mr2*AA.subs(u,1)-4*f0)==0
    assert sp.cancel((f0*sp.Rational(2,3)*Es/Fs-mr2*BB).subs(u,1))==0
print('Four populations, squared gaps, frequency and common powers verified.')
