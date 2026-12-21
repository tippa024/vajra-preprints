import numpy as np
import sympy as sy
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye;G=np.vstack(s)/np.sqrt(3);p=G@G.conj().T;q=I(6)-p
z=(1+1j*np.sqrt(8))/3
V=q-p
B=(z*I(6)+np.conj(z)*V)/2
U=np.block([[B,(z*I(6)-np.conj(z)*V)/2],[(z*I(6)-np.conj(z)*V)/2,B]])
print('unitarity',abs(U.conj().T@U-I(12)).max())
rng=np.random.default_rng(462)
errs=[]
for k in range(500):
 a=rng.normal(size=(3,3));a=I(3)+a.T@a
 m=rng.normal(size=(3,3));m=(m+m.T)/2
 ai=np.linalg.inv(a)
 X=ai@(a@m+m@a)@ai/2
 C=a@a;h=C/np.linalg.det(C)
 hdot=(a@m+m@a)/np.linalg.det(C)-2*h*np.trace(ai@m)
 K=np.linalg.solve(h,hdot)/2
 r=np.kron(X,I(2))@G
 signed=27*r.conj().T@B@B@r
 target=np.trace(K@K)-np.trace(K)**2
 errs.append(abs(signed-target*I(2)).max())
print('kinetic identity error',max(errs))
# Arbitrary simplex dimension, physical rate supported on one axis.
d=sy.Symbol('d',positive=True,integer=True)
# X=K-Tr(K)I/2, and K is a unit projector, so Tr(X^2)=d/4.
f=d/4-d*(1-d/2)**2
print('rank one test',sy.factor(f))
assert sy.simplify(f+d*(d-1)*(d-3)/4)==0
T=U[6:,:6]; c=z.real;u=z.imag
assert abs(T@B-1j*u*c*I(6)).max()<1.e-14
dual=[]
for _ in range(500):
 m=rng.normal(size=(3,3));x=(m+m.T)/2
 y=x-3*np.trace(x)*I(3)
 r=np.kron(y,I(2))@G
 rev=-3/u**2*r.conj().T@T@T@r
 dual.append([abs(rev-np.trace(y@x)*I(2)).max(),
              abs(y-3*np.trace(y)*I(3)/8-x).max()])
print('inverse sign and momentum errors',np.max(dual,0))
assert abs(U.conj().T@U-I(12)).max() < 1e-13
assert max(errs) < 1e-10
assert np.max(dual) < 1e-10
w=sy.Symbol('w',real=True)
axis=(1-2*w+d*w**2)-d*(1-d*w)**2
for sign in (-1,1):
 assert sy.simplify(axis.subs(w,(1+sign/sy.sqrt(d+1))/d)) == 0
print('Two alternative density exponents checked')
