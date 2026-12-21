import numpy as np
from scipy.linalg import polar,expm
def source(name,cut):
 r={};exec(open(name+'.py').read().split(cut)[0],r);return r
g=source('cosmos','S=S0;out')
d=source('line','rng=np.random')
m=source('moving','Q=[];Ws')
b=source('phase','rng=np.random')
I=np.eye;ad=lambda x:x.conj().T;err=lambda x:abs(x).max()
J=d['J'];U=d['U'];ref=g['S0'];flux=g['D0'];one=np.ones(3)
def R(S):return polar((I(6)+S@J)/2)[0]
# Only the complementary output is used for the drift.
def H(p):
 y=np.diag((p-p.sum())/2)
 r=np.kron(y,I(2))@b['G'];B=b['U'][6:,:6]
 z=-3/b['z'].imag**2*ad(r)@B@B@r
 return np.trace(z).real/2
def drift(p):
 return np.array([(H(p+v)-H(p-v))/2 for v in I(3)])
def kick(q,p,A,D,h):
 f=h*D[0]*np.exp(2*q[0]);p[0]-=D[0]*f;A[0]+=f
def read(S):
 L=g['L'];M=L@S@ad(L)
 z=M[3:,:3]@g['sq']((I(3)+M[:3,:3])/2,-.5)/2
 Y=g['clean'](np.r_[2*z.real.ravel(),2*z.imag.ravel()])
 a=Y[6:9]+1;w=a*Y[12:15]
 return np.log(a)-np.log(a).sum(),w-w.sum()/2,Y[:3],Y[3:6]
def store(q,p,A,E):
 a=np.exp(q-q.sum()/2);goal=np.r_[a-1,np.zeros(3)];x=np.zeros(6)
 for _ in range(10):
  f,B=g['metric'](x)
  if err(f-goal)<2.e-14:break
  x+=np.linalg.solve(B,goal-f)
 assert err(f-goal)<2.e-14
 return g['rebuild'](np.r_[A,E,-B.T@np.r_[(p-p.sum())/a,np.zeros(3)],x])
def reply(q):
 a=np.diag(np.exp(q-q.sum()/2))
 G,W=m['encode'](a/2)
 a=np.kron(I(2),np.kron(np.diag([1,*np.diag(a/2)]),I(2)))
 c=np.diag(np.sqrt(1-np.diag(a)**2))
 return G,W,np.block([[a,-c],[c,a]])
for n in [10,20,40,80,160]:
 S=ref;t=5/n;Z=R(S)@U;phase=1
 G,W,O=reply(read(S)[0]);Y=G;peak=0;constraint=0
 for i in range(n):
  q,p,A,E=read(S);kick(q,p,A,E,t/2)
  v=drift(p);q+=t*v
  P=d['F'](np.diag(v))
  phase*=np.exp(-1j*t*H(p))
  kick(q,p,A,E,t/2)
  constraint=max(constraint,abs(H(p)+E[0]**2*np.exp(2*q[0])/2))
  T=store(q,p,A,E)
  Z=R(T)@expm(2j*t*P)@ad(R(S))@Z
  # Test reply is transported along the moving background without loading it.
  H0=sum(m['F'])/5
  H1=H0/4+3*(W@H0@ad(W)+ad(W)@H0@W)/8
  G1,W1,O1=reply(q)
  Y=O1@ad(O)@W@expm(-1j*t*H1)@Y
  peak=max(peak,np.linalg.norm((I(32)-G1@ad(G1))@Y,2))
  G,W,O=G1,W1,O1;S=T
 print(n,err(S-g['tick'](ref,5)),constraint,peak,
  abs(np.linalg.det(ad(R(S)@U)@Z)-phase))
