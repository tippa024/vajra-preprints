import numpy as n
from itertools import combinations
from graph import I,J,D,metric,u,w
i,j=n.array(list(combinations(range(4),2))).T
def wedge(x):
 return (x[...,i,:,None]*x[...,j,None,:]-
         x[...,j,:,None]*x[...,i,None,:])[...,i,j]
tr=lambda x:x.swapaxes(-2,-1)
iv=n.linalg.inv
det=n.linalg.det
S=n.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/n.sqrt(3)
b=n.c_[n.ones(4),.67*S].T
V=abs(det(b))
E=n.vstack([n.zeros(4),I,I[i]+I[j],2*I])
loc=(-E[:,None,:]+E[None,:,:]).reshape(-1,4)
Z,r=n.unique(loc,axis=0,return_inverse=True); r=r.reshape(15,15)
sel=n.array([[list(map(tuple,E)).index(tuple(x+y))
              for y in I] for x in E[:5]])
def star(g,a,raw=False,pot=None,loops=24):
 G=g[r]; h=G[:,:5]; H=G[:,sel]
 dx=H-h[:,:,None]
 T=n.zeros_like(dx); K=iv(h)[:,:,None]
 for _ in range(loops):
  f=dx-tr(T)@h[:,:,None]@T
  T=.5*K@(f.swapaxes(-2,-1)+f.transpose(0,1,3,4,2)
           -f.transpose(0,1,3,2,4))
 Q=I+T
 X=Q[:,0,i]@Q[:,1+i,j]
 Y=Q[:,0,j]@Q[:,1+j,i]
 z=h[:,0,None]@X@iv(Y)
 L=((z-tr(z))/(2*a*a))[:,:,i,j]
 if raw:return L[0].T
 W=wedge(iv(h[:,0]))
 R=2*(W*L).sum(axis=(1,2))
 if pot is not None:
  A=pot[r]; t=n.arange(5,11)
  f=((A[:,0,i]+A[:,1+i,i])+(A[:,1+i,j]+A[:,t,j])
     -(A[:,1+j,i]+A[:,t,i])-(A[:,0,j]+A[:,1+j,j]))/(2*a)
  R-=2*n.einsum("bi,bij,bj->b",f,W,f)
 err=abs((tr(Q)@h[:,:,None]@Q-H)).max()
 return n.sqrt(-det(h[:,0]))@R,err,R[0]
def chart(x,v,s):
 t,*y=x; d=v@y
 H=I.copy(); H[0,1:]=(u*d+s*d*d/2)*v
 p=metric(n.r_[t+u*d*d/2+s*d**3/6,y])
 return b.T@H.T@p@H@b
mask=(Z==0).all(axis=1)
def test(v,s,a):
 g=n.array([chart(a*b@x,v,s) for x in Z])
 out=[]; err=0
 for k,d in enumerate(I):
  o=n.outer(I[0],d)*(-1 if k==0 else 1)
  q=g.astype(complex); q[mask]+=1.e-20j*b.T@(o+o.T)@b
  z,e,R=star(q,a);out.append(z.imag/1.e-20/V);err=max(err,e)
 return n.r_[out,R.real],err
if __name__=='__main__':
 ref=n.r_[.47947926,.34078873,-.35272730,-.04125752,1.28449851]
 for a in [.04,.02,.01,.005,.0025]:
  rows=[]; loss=[]
  for v in n.vstack([n.zeros(3),D/n.sqrt(2)]):
   for s in [w,-w]:
    p,e=test(v,s,a);q,f=test(v,s,-a)
    rows.append((p+q)/2);loss.extend([e,f])
  y=n.array(rows)
  print(a, n.linalg.norm((y-ref)[:,:4],axis=1).max(),
        abs(y[:,4]-ref[4]).max(),max(loss),y[0])
