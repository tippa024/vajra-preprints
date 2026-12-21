import numpy as np
I=np.eye(4)
i,j=np.triu_indices(4,1)
r,t=np.triu_indices(4)
D=np.vstack([I,I[i]-I[j]])
def B(u):
 return np.r_[u*u.sum(),-u[i]*u[j]]
def L(u):
 return D@u/(D*D).sum(axis=1)
def U(u):return np.r_[u,u[r]*u[t],B(u)*L(u)]
rng=np.random.default_rng(489)
M=rng.normal(0,.2,(4,4,4))
def metric(x):
 A=I+np.einsum('i,ijk->jk',np.sin(x),M)
 return A.T@np.diag([-1.,1,1,1])@A
def coeff(z,d,k):
 x=z if k<4 else z-a*I[j[k-4]]
 return d@metric(x)@d
def V(z):
 yp=np.array([coeff(z,d,k) for k,d in enumerate(D)])
 ym=np.array([coeff(z-a*d,d,k) for k,d in enumerate(D)])
 def p(x):
  u=x-z
  return -B(u)@(yp+ym+(yp-ym)*L(u)/a)/4
 return Xinv@np.array([p(x)-p(0*I[0]) for x in W])
W=np.vstack([I,-I,I[r]+I[t],I[i]+I[j]])
W=np.vstack([W,-W,2*I[i]+I[j],I[i]+2*I[j]])
Xinv=np.linalg.pinv(np.array([U(x) for x in W]))
def chord(z,f):
 return np.array([(f(z+a*d)-f(z))/a for d in I])
for a in [.16,.08,.04,.02]:
 tests=[]
 for z in rng.uniform(-.3,.3,(24,4)):
  H=chord(z,U)@chord(z,V).T
  tests.append(np.max(abs((H+H.T)/2-metric(z))))
 print(a,max(tests))
