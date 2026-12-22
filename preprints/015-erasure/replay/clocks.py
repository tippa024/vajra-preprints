"""Double commutator test on a periodic, spatially varying, balanced coin."""
import numpy as np
from math import pi,sqrt
signs=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def run(n,order=2):
 d=2*pi/n; h=d/sqrt(3)
 x,y,z=np.ogrid[0:n,0:n,0:n]
 x=x*d;y=y*d;z=z*d
 u=.55*np.cos(x-y+z);v=.27*np.sin(x+z)
 r1=np.sqrt((1+u)/3);r2=np.sqrt((1-u+v)/3);r3=np.sqrt((1-v)/3)
 V=[]
 for a,b,c in signs:
  L=np.sqrt(1+a*r1)
  V.append((L/2,(b*r2-1j*c*r3)/(2*L)))
 axes=(0,1,2)
 def H(psi):
  out=np.zeros_like(psi)
  for (a,b),w in zip(V,signs):
   g=a*psi[0]+b*psi[1]
   val=np.roll(g,w,axes)-np.roll(g,tuple(-s for s in w),axes)
   if order==4:
    w2=tuple(2*s for s in w)
    val=(8*val-np.roll(g,w2,axes)+np.roll(g,tuple(-s for s in w2),axes))/6
   out[0]+=a*val;out[1]+=b.conj()*val
  return out*(.5j/h)
 N=1+.2*np.sin(x);M=1+.3*np.cos(y)+.1*np.sin(z)
 f=np.sin(x+y)+np.cos(y+z)+.2*np.cos(x-z)
 def L(a,p):return (a*H(p)+H(a*p))/2
 def comm(p):return L(N,L(M,p))-L(M,L(N,p))
 psi=np.array([np.exp(1j*(x+z-y)),(.6+.2j)*np.cos(x-y+z)])
 meas=comm(f*psi)-f*comm(psi)
 deriv=[np.cos(x+y)-.2*np.sin(x-z),np.cos(x+y)-np.sin(y+z),-np.sin(y+z)+.2*np.sin(x-z)]
 s=[-.2*M*np.cos(x),-.3*N*np.sin(y),.1*N*np.cos(z)]
 target=0;control=0
 for i in range(3):
  a,b=[(j,k) for j in range(4) for k in range(j+1,4) if signs[j][i]==signs[k][i]][0]
  prob=np.abs(V[a][0]*V[b][1]-V[a][1]*V[b][0])**2
  target-=3*(1-4*prob)*deriv[i]*s[i]
  control-=deriv[i]*s[i]
 true=target*psi
 error=lambda w:np.linalg.norm(w-true)/np.linalg.norm(true)
 return error(meas),error(control*psi)
if __name__=='__main__':
 results=[]
 for n in (12,24,48,96):
  a,b=run(n);c,_=run(n,4);print(n,a,c,b,flush=True);results.append(a)
 assert results[-1]<b and 3.5<results[-2]/results[-1]<4.5
