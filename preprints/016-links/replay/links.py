import numpy as np
import itertools as it
from scipy.linalg import eigh,null_space
from math import *
edge=list(it.combinations(range(4),2))
B=np.zeros((4,6),int)
for a,(i,j) in enumerate(edge): B[i,a]=1;B[j,a]=-1
bits=(np.arange(64)[:,None]>>np.arange(6))%2
even=np.flatnonzero(bits.sum(1)%2==0); odd=np.flatnonzero(bits.sum(1)%2==1)
I=np.eye(64)
D=np.diag(((bits@abs(B.T)-1)**2).sum(1))
X=[I[np.arange(64)^2**i] for i in range(6)]
n=[np.diag(s) for s in bits.T]
V=sum((B.T@B)[i,j]*X[i]@X[j] for i,j in it.combinations(range(6),2))
def cut(m,k=odd):return m[np.ix_(k,k)]
rows=np.array([[1, 0, -1, 1, 0, 1, 1], [2, 1, 0, -1, 1, 0, 1], [4, -1, 1, 0, 1, 1, 0], [8, -1, -1, 0, 1, -1, 0], [13, 0, 1, 0, 0, -1, 0], [14, 1, 0, 0, 1, 0, 0], [16, 1, 0, 1, 1, 0, -1], [19, 0, 0, -1, 0, 0, -1], [22, -1, 0, 0, 1, 0, 0], [26, -1, 0, 0, 1, 0, 0], [28, 1, 0, 0, 1, 0, 0], [32, 0, -1, -1, 0, 1, -1], [35, 0, 0, 1, 0, 0, -1], [37, 0, 1, 0, 0, 1, 0], [41, 0, -1, 0, 0, -1, 0], [44, 0, 1, 0, 0, -1, 0], [49, 0, 0, -1, 0, 0, 1], [50, 0, 0, 1, 0, 0, 1]])

W=np.zeros((64,6),dtype=int)
W[rows[:,0]]=rows[:,1:]
L=np.zeros((64,2),dtype=int)
L[[7,25,42,52],0]=[1,-1,1,-1]
L[[11,21,38,56],1]=[1,-1,1,-1]
A=W/np.sqrt(8)
M=L/2
E=np.hstack((A,M))
P=E@E.T
pa=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
G=np.kron(np.eye(2),np.vstack(pa)/np.sqrt(3))
F=np.kron(A,M)@G
alpha=[np.kron(pa[1],s) for s in pa]
basis=np.arange(64)
T=[np.ravel(bits[:,i,None]-bits[None,:,i]) for i in range(6)]
Fv=[T[i]+T[5-i] for i in range(3)]+[T[5-i]-T[i] for i in range(3)]
I4=np.eye(4)
read=lambda t:F.conj().T@(t[:,None]*F)

if __name__ == "__main__":
    comm = D @ V - V @ D
    assert np.linalg.matrix_rank(cut(comm)) == 24
    np.testing.assert_allclose(E.T @ E, np.eye(8), atol=2e-15)
    np.testing.assert_allclose(comm @ E, 0, atol=2e-14)
    np.testing.assert_allclose(F.conj().T @ F, I4, atol=2e-15)
    np.testing.assert_allclose(E[even], 0)
    np.testing.assert_allclose(3*np.eye(8) - E.T @ sum(n) @ E,
                               np.diag([1]*6 + [0]*2), atol=2e-15)
    print("Odd commutator rank, basis, charge and spinor isometry passed.")
