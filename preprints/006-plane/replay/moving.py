import numpy as np
from scipy.linalg import expm
k=np.kron
I=np.eye
ad=lambda x:x.conj().T
err=lambda x:np.linalg.norm(x,2)
rng=np.random.default_rng(365)
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
v=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
C=1j*np.array([[0,1,1,1],[-1,0,1,-1],[-1,-1,0,1],[-1,1,-1,0]])/np.sqrt(3)
D=np.vstack([I(2),*(1j*s)]).reshape(4,2,2)
block=lambda g:np.einsum('ab,acd->acbd',I(4),g).reshape(8,8)
U=k(C,I(2))@block(np.einsum('ai,ijk->ajk',v,s)/np.sqrt(3))
L=block(D)@k(ad(C),I(2))@U@k(np.c_[np.ones(4),v]/2,I(2))
G=np.vstack((np.zeros((2,2)),*s))/np.sqrt(3)
print('encoding',err(L@G-D.reshape(8,2)/2),err(ad(L)@L-I(8)))
from scipy.linalg import block_diag

X,Y,Z=s;A=k(I(2),G);ad0=ad(L)@U@L
M=block_diag(k(I(2),ad0),(I(16)+1j*np.sqrt(8)*k(Z,I(8)))/3)
def encode(b):
 w,o=np.linalg.eigh(block_diag(1.,b))
 e=k(I(2),k(block_diag(1.,b),I(2)))
 c=k(I(2),k((o*np.sqrt(1.-w**2))@o.T,I(2)))
 B=np.block([[e,-c],[c,e]])
 return B[:,:16]@A,B@M@ad(B)
def random_b():
 q,_=np.linalg.qr(rng.normal(size=(3,3)))
 return (q*rng.uniform(.1,.95,3))@q.T
def cf(b):return np.linalg.det(b)*np.linalg.inv(b).T
F=[];a=np.array([k(X,p) for p in s])
for i in range(3):
 j,h=(i+1)%3,(i+2)%3
 e=np.outer(I(3)[j],I(3)[h])
 f=k(X,k(block_diag(0.,-6j*(e-e.T)),I(2)))
 F.append(block_diag(f,np.zeros((16,16))))

if __name__ == "__main__":
    Q=[];Ws=[];vel=[];pair=[]
    al=np.einsum('ai,ijk->ajk',v/np.sqrt(3),a)
    def dot(B,C):return B@C-C@B
    for _ in range(30):
     b=random_b();g,w=encode(b);Q.append(g);Ws.append(w)
     vel.append(max(err(ad(g)@f@g-np.einsum('i,ijk->jk',row,a))
      for row,f in zip(cf(2*b),F)))
     B=rng.normal(size=(3,3));B=(B+B.T)/2
     d=np.einsum('ai,ijk->ajk',-v@B/np.sqrt(3),a)
     e=sum(np.trace(dot(al[i],al[j])@dot(d[i],d[j])) for i in range(4)
           for j in range(i))*9/128
     pair.append(abs(e-np.trace(B@B)+np.trace(B)**2))
    print('metric and commutator errors',max(vel),max(pair))
    T=block_diag(*Q[:3]);W=block_diag(*Ws[:3]);P=T@ad(T)
    h=rng.normal(size=(3,3));h=h+h.T
    H=k(h,I(32))+k(I(3),sum(F)/5)
    R=.25*H+.375*(W@H@ad(W)+ad(W)@H@W)
    print('coupling norm',err((I(96)-P)@R@T))
    p=T[:,0];u=W@expm(-.11j*R)
    for n in range(200):p=u@p
    print('shape probabilities',np.sum(abs(p.reshape(3,32))**2,axis=1))
    print('error',err(p-T@expm(-22j*ad(T)@H@T)[:,0]))
    # All initial states, comparing reciprocal, wrong weights and bare coupling.
    for Y in [R,.2*H+.4*(W@H@ad(W)+ad(W)@H@W),H]:
     u=W@expm(-.11j*Y)
     A=T;peak=0.
     for n in range(200):
      A=u@A;peak=max(peak,err((I(96)-P)@A))
     print('peak leakage, final operator error',peak,err(A-T@expm(-22j*ad(T)@H@T)))
    print('unitary defect of W',err(ad(W)@W-I(96)))
    print('retained isometry defect',err(ad(T)@T-I(12)))
