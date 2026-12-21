import numpy as np
from scipy.linalg import expm
I=np.eye; k=np.kron; E=I(3)
X,Y,Z=s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
b=k(Z,I(2));a=[k(X,t) for t in s]
G=np.vstack(s)/np.sqrt(3); V=k(I(2),G); P=V@V.conj().T
adj=lambda H:H.conj().T
err=lambda H:abs(H).max()
K=[];F=[]
for i in range(3):
 j,l=(i+1)%3,(i+2)%3
 A=np.outer(E[j],E[l])
 K.append((k(Z,A+A.T)+1j*k(X,A-A.T))/2)
 F.append(k(-1j*(A-A.T),I(2))+k(I(3),s[i]/2))
K=np.array(K)
t=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
R=sum(expm(1j*d*np.pi/2*np.einsum('i,ijk->jk',n,F)) for n in t for d in (1,-1))/8
print('quarter comparison',err(k(I(2),R)-P/np.sqrt(2)))
print('velocity',max(err(adj(V)@k(K[i],I(2))@V+a[i]/3) for i in range(3)))
def build(T,m=.2):
 n=len(T[0]);r=I(n);H=np.zeros((4*n,)*2,complex);W=np.zeros((6*n,)*2,complex)
 for A,D,B in zip(a,T,K):
  c=(D+adj(D))/2; z=(D-adj(D))/(2j)
  r=r-c/3;H+=k(A,z)/3;W+=k(B@B,c)-1j*k(B,z)
 return H+k(b,m*I(n)+r@r/4),r,W
rng=np.random.default_rng(275)
n=3;d=n**3
T=[np.diag(np.exp(1j*rng.normal(size=d)))@np.roll(I(d).reshape(n,n,n,d),-1,j).reshape(d,d) for j in range(3)]
H,r,W=build(T);g=np.diag(np.exp(1j*rng.normal(size=d)))
h,_,_=build([g@D@adj(g) for D in T]);u=k(I(4),g)
print('unitarity, gauge, min |E|',err(adj(W)@W-I(6*d)),err(h-u@H@adj(u)),abs(np.linalg.eigvalsh(H)).min())
for n in [16,32,64,128,256,512]:
 phi=2*np.pi/n
 T=[np.diag(np.exp(-1j*phi*np.arange(n))),np.roll(I(n),1,axis=0),I(n)]
 H,r,_=build(T);v=np.linalg.eigh(r)[1][:,0]
 z=[np.linalg.norm(H@k(w,v))**2 for w in I(4)[:2]]
 print('g probe',n,9*(z[1]-z[0])/phi)
