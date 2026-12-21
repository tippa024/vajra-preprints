import numpy as np
from itertools import product
from scipy.sparse import csr_matrix, eye, kron, diags
from scipy.sparse.linalg import expm_multiply
v=list(product([0,1],repeat=3))
ed=[(x,x^(4>>i),i) for x in range(8) for i in range(3) if not v[x][i]]
D=np.zeros((8,12),int)
for a,(x,y,i) in enumerate(ed):D[x,a]=1;D[y,a]=-1
tree=[next(a for a,e in enumerate(ed) if e[1]==y) for y in range(1,8)]
off=[a for a in range(12) if a not in tree]
M=np.rint(np.linalg.inv(D[1:,tree])).astype(int)
s={}
for x in range(8):
 for z in product(range(-1,2),repeat=5):
  E=np.zeros(12,int);E[off]=z
  E[tree]=M@(np.eye(8,dtype=int)[x,1:]-D[1:,off]@z)
  if max(abs(E))<=1:s[x,tuple(E)]=len(s)
n=len(s);print('basis',n,4*n)
F=np.array([E for x,E in s]);xs=np.array([x for x,E in s])
assert np.array_equal(F@D.T,np.eye(8)[xs]-np.eye(8)[0])
T=[np.zeros((n,n)) for i in range(3)];L=np.zeros((n,n));A=np.eye(12,dtype=int)
for a,(x,y,i) in enumerate(ed):
 for u in np.where(xs==x)[0]:
  if F[u,a]>-1:T[i][s[y,tuple(F[u]-A[a])],u]=1
for i in range(3):
 for j in range(i):
  for x in range(8):
   if v[x][i]+v[x][j]:continue
   def f(x,k):return A[ed.index((x,x^(4>>k),k))]
   p=f(x,i)+f(x^(4>>i),j)-f(x^(4>>j),i)-f(x,j)
   assert not any(D@p)
   for u in range(n):
    if max(abs(F[u]-p))<=1:L[s[xs[u],tuple(F[u]-p)],u]+=1
X,Y,Z=S=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
T=list(map(csr_matrix,T));r=eye(n)-sum(g+g.T for g in T)/6
beta=np.kron(Z,np.eye(2))
H=kron(beta,.2*eye(n)+r@r/4)+sum(kron(np.kron(X,w),(g-g.T)/(6j))
 for w,g in zip(S,T))
E2=(F*F).sum(1);K=12*eye(n)-csr_matrix(L+L.T)
assert not (H-H.getH()).nnz
q=np.zeros(4*n);q[s[0,(0,)*12]]=1
for b in [0,.1]:
 J=(H+kron(eye(4),.1*diags(E2.astype(float))+b*K)).tocsr()
 B=expm_multiply(-1j*J,q,start=0,stop=6,num=49)
 charge=abs(B.reshape(49,4,n))**2
 d=charge.sum(1);g=d@F@D.T-d@np.eye(8)[xs]+np.eye(8)[0]
 print('b',b,'Gauss',abs(g).max(),'norm',abs(d.sum(1)-1).max())
 print('energy drift',abs((B.conj()*(J@B.T).T).sum(1)-q@J@q).max())
 for a in [8,24,48]:print('time, away, opposite, flux2',a/8,d[a,xs!=0].sum(),
    d[a,xs==7].sum(),d[a]@E2)
 assert abs(g).max()<1.e-11 and abs(d.sum(1)-1).max()<1.e-11
 assert abs(d[48,xs!=0].sum()-(.542813 if b==0 else .480122))<1.e-6
assert n==429
