import numpy as np
from scipy.linalg import expm
from itertools import combinations
I=np.eye; adj=lambda x:x.conj().T; norm=np.linalg.norm
E=[(0,2),(0,3),(0,1),(1,2),(2,3),(3,1)]
D=np.diag([1,1,1,1,1,-1])
L=np.vstack(([[1,1,0,1,0,1],[0,1,1,-1,1,0],[1,0,1,0,-1,-1]],
 1j*np.array([[-1,1,0,1,0,-1],[0,-1,1,1,1,0],[1,0,-1,0,1,-1]])))/2
J=adj(L)@np.diag([1]*3+[-1]*3)@L
V=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/2
f=lambda M:np.array([[M[a,c]*M[b,d]-M[a,d]*M[b,c] for c,d in E] for a,b in E])
star=lambda r:np.prod([np.sign(r[j]-r[i]) for i,j in combinations(range(4),2)])
H=np.array([[star(e+g) for g in E] for e in E])
U=D@np.array([[.5*(v[b]-v[a]) for v in V.T] for a,b in E])
assert np.array_equal(D@(I(6)-2*f(V@V.T))@D,J)
assert np.array_equal(U@U.T,(I(6)+J)/2)
assert np.array_equal(D@H@f(V@V.T)@H@D,U@U.T)
F=lambda X:D@H@f(V@X@V.T)@H@D
q=lambda X:np.trace(X@X)-np.trace(X)**2
assert np.array_equal(L@U,-I(6)[:,:3])
assert np.array_equal(L@D@H@D@U,-1j*I(6)[:,3:])
base=[M+M.T for M in I(9).reshape(9,3,3)]
for X in base:
 for Y in base: # exact dyadic quadratic polarization
  A=X+Y; B=F(A)
  cof=A@A-np.trace(A)*A-q(A)*I(3)/2
  assert np.array_equal(U.T@B@U,cof)
  assert np.array_equal(J@B,B) and 2*np.trace(B)==-q(X+Y)
idx=np.array(list(combinations(range(6),3)))
line=lambda A:np.linalg.det(A[idx])

if __name__ == "__main__":
    rng=np.random.default_rng(147);W=I(6);R=U;z=1;out=[]
    for k in range(1000):
     M=rng.normal(size=(3,3));X=(M+M.T)/2
     L0=rng.normal(size=(6,6))+1j*rng.normal(size=(6,6))
     Z=np.linalg.qr(L0)[0]
     t=.03*rng.normal()
     G=Z@expm(2j*t*F(X))@adj(W)
     R=G@R
     z*=np.exp(-1j*t*q(X))
     out.append([norm(G@W@J@adj(W)@adj(G)-Z@J@adj(Z)),
       norm(line(R)-z*line(Z@U)),norm(R@adj(R)-Z@U@U.T@adj(Z))])
     W=Z
    print('intertwining, accumulated phase, plane',np.max(out,0))
    assert np.max(out) < 5.e-10
