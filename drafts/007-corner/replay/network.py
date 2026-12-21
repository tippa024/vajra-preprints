from diamond import *
from multiprocessing import Pool
def point(args):
 t,y,d,e,a=args
 p,q,l,v,k=y;zero=n.zeros(3);r=zero.copy()
 def sample(a,r):
  u,z=(a*Z@b.T)[:,:2].T
  P,A,H=y[:3,None]+d[:3,None]*z+.5*e[:3,None]*z**2
  P+=u*(v+z*d[3])+.5*r[0]*u*u
  A+=u*(k+z*d[4])+.5*r[1]*u*u
  H+=u*r[2];g=n.zeros((len(u),4,4))
  g[:,1,1]=n.exp(2*(P+H));g[:,0,0]=-g[:,1,1]
  g[:,2,2]=(t+u)**2*n.exp(2*P);g[:,3,3]=n.exp(-2*P)
  out=[]
  for i in range(3):
   G=g.astype(complex);F=(A[:,None]*b[3]).astype(complex)
   if i==0:G[mask]+=2e-20j*g[mask]@n.diag([1,1,1,-1])
   if i==1:F[mask]+=1e-20j*b[3]
   if i==2:G[mask,0,0]+=2e-20j*g[mask,0,0]
   z=star(b.T@G@b,a,pot=F,loops=7)[0]
   out.append(z.imag*1e20/V)
  return n.array(out)
 jac=n.array([-4*t,-4*t*n.exp(2*p),2.])
 for _ in range(3):
  delta=(sample(a,r)+sample(-a,r))/(2*jac)
  r-=delta
 return n.r_[v,k,r[2],r[:2],abs(delta).max()]
def net(n0,steps,a,pool):
 dx=2*n.pi/n0;x=n.arange(n0)*dx
 y=n.zeros((5,n0));y[1]=.22*n.cos(x)+.09*n.cos(2*x)
 def rhs(t,y):
  d=(n.roll(y,-1,1)-n.roll(y,1,1))/(2*dx)
  e=(n.roll(y,-1,1)-2*y+n.roll(y,1,1))/dx**2
  return n.array(pool.map(point,[(t,*p,a) for p in zip(y.T,d.T,e.T)])).T
 dt=.15/steps;er=0
 for j in range(steps):
  t=1+j*dt;F=rhs(t,y);G=rhs(t+dt/2,y+dt*F[:5]/2)
  y+=dt*G[:5];er=max(er,G[-1].max(),F[-1].max())
 return y,er
if __name__=='__main__':
 from wave import solve
 p,q,P,Q,l=solve(512,end=1.15)[0]
 R=n.array([p,q,l,P/1.15,Q*n.exp(-2*p)/1.15])
 with Pool(5) as pool:
  for m in (16,32,64):
   y,e=net(m,m//4,.32/m,pool)
   print(m,e,abs(y-R[:,::512//m]).max(axis=1))
   print(y[:,0],abs(y[0]).max(),flush=True)
