import numpy as n
from functools import lru_cache
en=n.einsum; inv=n.linalg.inv; tr=n.trace; Z=n.zeros(4)
I=n.eye(4); J=n.diag([-1.,1.,1.,1.]); E=I[1:,1:]
D=n.array([E[i]+s*E[(i+1)%3] for i in range(3) for s in [1,-1]])
T=n.vstack([I[0],n.c_[n.zeros(6),D]])
rng=n.random.default_rng(319)
A,B=rng.normal(0,.085,(2,6,4,4)); L=rng.normal(0,.65,(6,4))
def metric(x):
 t=L@x
 p=I+en('a,aij->ij',n.sin(t),A)+en('a,aij->ij',1-n.cos(t),B)
 return p.T@J@p
def grad(f,x,m=0):
 def der(e):
  return (8*(f(x+e)-f(x-e))+f(x-2*e)-f(x+2*e))/(12*dx)
 d=n.stack([der(e) for e in T[1:]])
 y=en('ai,a...->i...',D,d)/4
 return y if m else n.concatenate(([der(T[0])],y))
def gamma(g,x,m=0):
 d=grad(g,x,m)
 return .5*en('kl,lij->kij',inv(g(x)),d.transpose(2,0,1)+d.transpose(2,1,0)-d)
def ric(G,x,m=0):
 y=G(x); z=grad(G,x,m)
 R=en('kkij->ij',z)-en('jkki->ij',z)
 return R+en('kkl,lij->ij',y,y)-en('kil,ljk->ij',y,y)
u,w,alpha=.33,.57,.2
def replies(v,b):
 @lru_cache(None)
 def tab(key):
  t,*y=dx*n.array(key); a=v@y
  H=I.copy(); H[0,1:]=(u*a+b*a*a/2)*v
  return H.T@metric(n.r_[t+u*a*a/2+b*a**3/6,y])@H
 g=lambda x:tab(tuple(x)); h=lambda x:g(x)[1:,1:]
 cache=lru_cache(None)(lambda key:gamma(h,n.array(key),1))
 G=lambda x:cache(tuple(x))
 def data(x):
  k=gamma(g,x)[0,1:,1:]/n.sqrt(-inv(g(x))[0,0])
  H=inv(h(x)); P=H@k; s=k-h(x)*tr(P)
  q=tr(P@P)-tr(P)**2; r=tr(H@ric(G,x,1))
  return r-q,n.array([s,(1+2*alpha*(r-q/3))*s])
 r,s=data(Z); y=G(Z); m=grad(lambda x:data(x)[1],Z,1)
 j=en('iaij->aj',m)-en('kii,akj->aj',y,s)-en('kij,aik->aj',y,s)
 return n.c_[[r,r+alpha*r*r],2*j],v@s[0]@v
if __name__=="__main__":
 for dx in [.08,.04,.02,.01,.005]:
  g=lambda x:metric(dx*x)
  R=ric(lambda x:gamma(g,x),Z); ref=2*R[0]+I[0]*tr(J@R)
  base=replies(n.zeros(3),0)[0]; out=[]; checks=[]
  for v in D/n.sqrt(2):
   plus,z=replies(v,w); minus,_=replies(v,-w);out.extend([plus,minus])
   checks.append([v@(plus-minus)[1,1:],32*alpha*w*z*z/3])
  M=n.array(out); got,expected=n.array(checks).T
  print(dx,ref,got)
  print(dx,n.linalg.norm(M[:,0]-ref,axis=1).max(),abs(M[:,1,0]-base[1,0]).max(),
        abs(got).max(),abs(got-expected).max())
