import numpy as np
roll=np.roll
def solve(n,h=.0,back=True,light=True,end=2.):
 x=np.arange(n)*(2*np.pi/n); dx=x[1]
 D=lambda u:(roll(u,-2)-8*roll(u,-1)+8*roll(u,1)-roll(u,2))/(-12*dx)
 def fields(s,U):
  p,A,P,Q,l=U
  t=s+h*np.sin(x)*np.sin(np.pi*(s-1))**2
  c=h*np.cos(x)*np.sin(np.pi*(s-1))**2
  b=1+h*np.sin(x)*np.pi*np.sin(2*np.pi*(s-1))
  d=(1-c*c)/b
  m=np.exp(2*p) if light else 1.
  px=D(p); ax=D(A)
  v=(P/t-c*px)/d; w=(Q/(t*m)-c*ax)/d
  j=v/b; k=w/b
  f=px-c*j; g=ax-c*k
  lt=t*(j*j+f*f+m*(k*k+g*g)); lz=2*t*(j*f+m*k*g)
  rhs=np.array([v,w,D(t*(b*px-c*v))+back*b*t*m*(k*k-g*g),
                D(t*m*(b*ax-c*w)),b*lt])
  return rhs, D(l)-lz-c*lt
 U=np.zeros((5,n))
 U[1]=.22*np.cos(x)+.09*np.cos(2*x)
 step=(end-1)/n; peak=0.
 f=lambda s,y:fields(s,y)[0]
 for i in range(n):
  s=1+i*step; d=step/2
  a,res=fields(s,U);peak=max(peak,abs(res).max())
  b=f(s+d,U+d*a); c=f(s+d,U+d*b)
  e=f(s+step,U+step*c)
  U+=step*(a+2*b+2*c+e)/6
 return U,max(peak,abs(fields(end,U)[1]).max())
if __name__=='__main__':
 for n in (32,64,128,256,512):
  U,m=solve(n);T,q=solve(n,.13);F,z=solve(n,0.,False,False)
  print(n,abs(U-T).max(),q,m,abs(U[0]).max(),abs(U[1]-F[1]).max())
  print('U(0)',U[:,0])
