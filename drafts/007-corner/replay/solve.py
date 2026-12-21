from diamond import *
from scipy.optimize import root
X=n.eye(3)
K=n.array([[.12,-.03,.02],[-.03,-.07,.04],[.02,.04,.09]])
E0=n.array([.11,-.07,.08]); B=n.array([.06,.09,-.12])
L=n.array([.08,-.01,-.06]); en=E0@E0+B@B
trK=n.trace(K)
alpha=(trK**2-n.trace(K@K)-2*en)/12
d=-n.cross(E0,B)
H=2*((en+4*alpha)*X-2*(n.outer(E0,E0)+n.outer(B,B))
     -trK*K+2*K@K)
Y=(2*K-X*trK)@E0+2*L
ix=n.triu_indices(3)
def sym(z):
 q=n.zeros((3,3));q[ix]=z[:6]
 return q+q.T-n.diag(n.diag(q))
def seed(a,z):
 t,*r0=(a*Z@b.T).T
 r0=n.array(r0).T
 r2=(r0*r0).sum(1)
 g=n.tile(J,(len(t),1,1))
 g[:,1:,1:]+=n.einsum('b,ij->bij',alpha*r2+2*t*(r0@d),X)
 g[:,1:,1:]+=2*t[:,None,None]*K+t[:,None,None]**2*sym(z)/2
 A=.5*n.cross(B,r0)+t[:,None]*E0
 A+=(r2[:,None]*L+t[:,None]**2*z[6:])/2
 return (b.T@g@b).astype(complex),(A@b[1:]).astype(complex)
def station(z,a):
 # independent site changes in six metric and three phase components
 out=[]
 for k in n.eye(9):
  g,p=seed(a,z)
  g[mask]+=1e-20j*b[1:].T@sym(k)@b[1:]
  p[mask]+=1e-20j*k[6:]@b[1:]
  out.append(star(g,a,pot=p)[0].imag*1e20/V)
 return n.array(out)
def eq(z):
 return .5*(station(z,a)+station(z,-a))
target=n.r_[H[ix],Y]
print('reference',target)
prev=None
for a in [.04,.02,.01,.005]:
 sol=root(eq,n.zeros(9),tol=1.e-8,options=dict(eps=1.e-9))
 print(a,abs(sol.fun).max(),abs(sol.x-target).max(),sol.nfev)
 print(sol.x)
 if prev is not None:print("extrapolated",abs((4*sol.x-prev)/3-target).max())
 prev=sol.x
