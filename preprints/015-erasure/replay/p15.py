"""Selective attenuation and the homogeneous two-beam comparison."""
import numpy as np
from math import sqrt, exp, acos, sin, cos
from scipy.integrate import solve_ivp
K=1.; kappa=1.; H=sqrt(kappa*K/3)
def ruler(b):
 r=1/sqrt(1+2*exp(6*b))
 s=sqrt(1-r*r)
 return r,s,-3*r*s*s,3*r*r*s
def free(t,y):
 a,b,p,q=y
 r,s,_,_=ruler(b)
 f=exp(-2*a+2*b)*sqrt(3)*r
 G=f*kappa*(q*q-p*p)/12
 return np.array([-kappa*p*f/6,kappa*q*f/6,2*G,(1-3*r*r)*G])
def rhs(t,y,lam=1):
 out=free(t,y)
 out[3]-=2*lam/(1+lam)*K*sqrt(3)*ruler(y[1])[2]
 return out
def exact(l):
 X=H*l;Y=(exp(2*X)-1)/2
 return np.array([(Y+X)/2,(Y-X)/2,-3*H*(exp(2*X)+1)/kappa,3*H*(exp(2*X)-1)/kappa])
def con(y):
 a,b,p,q=y
 return kappa*(q*q-p*p)/12+K*exp(2*(a-b))
def test(n,T=0.8,lam=1):
 y=exact(0);dt=T/n
 r,s,_,_=ruler(y[1])
 z=np.sqrt(np.array([(1+r)/2,(1-r)/2],complex))
 D=np.exp(-1j*dt*sqrt(3)*K*np.array([1,-1]))
 peak=0;slot=0;dk=0
 for i in range(n):
  r,s,u,v=ruler(y[1])
  v0=np.sqrt([(1+r)/2,(1-r)/2])
  z=lam*z+(1-lam)*v0*np.vdot(v0,z)
  z/=np.linalg.norm(z)
  zz=np.array([r*z[0]+s*z[1],s*z[0]-r*z[1]])
  dz=np.array([u*z[0]+v*z[1],v*z[0]-u*z[1]])
  kick=np.vdot(zz,dz).imag
  dk+=kick
  y[3]+=kick
  z=D*zz
  f=lambda x:dt*free(0,x)
  a=f(y);b=f(y+a/2);c=f(y+b/2);d=f(y+c)
  y=y+(a+2*b+2*c+d)/6
  peak=max(peak,abs(con(y)))
  r,s,_,_=ruler(y[1])
  slot=max(slot,abs(z[0]*sqrt((1-r)/2)-z[1]*sqrt((1+r)/2)))
 return y,peak,slot,dk
if __name__=='__main__':
 for lam in (0,.25,.5,.75,1):
  ref=solve_ivp(lambda t,y:rhs(t,y,lam),[0,.8],exact(0),method='DOP853',atol=1e-14,rtol=1e-13).y[:,-1]
  print('retained amplitude, alpha, beta, constraint',lam,ref[0],ref[1],con(ref))
  for n in (256,1024,4096):
   y,defect,slot,dk=test(n,lam=lam)
   err=max(abs(y-ref))
   print(n,'%.8g %.8g %.8g %.8g'%(err,defect,slot,y[1]))
  assert err<.001
  if lam==1:assert max(abs(exact((ref[0]-ref[1])/H)-ref))<1e-11
  if lam==0:assert abs(y[1])<1e-12 and abs(y[0]-np.log(1+.8*H))<1e-12
  if 0<lam<1:assert con(ref)<0
