import numpy as np
from rectify import W0, I, e, w, sq, adj, j, weights, L, err, chart, b, D
from scipy.linalg import solve_sylvester, block_diag
def metric(X):
 Y=W0.copy();mask=~I(3,dtype=bool)
 Y[mask]+=1j*X/2
 Y[e,e]=0
 r=.5-np.einsum('ijk,ij->k',w,abs(Y)**2)
 Y[e,e]=np.sign(W0.diagonal())*np.sqrt(r)
 Q=sq(I(3)-adj(Y)@Y,.5)
 V=np.vstack([Q,Y])
 B=2*V@adj(V)-I(6)
 A=-np.angle(B[e+3,e]/j[e+3,e])
 R=np.exp(-1j*(weights@A))[:,None]*(adj(L)@np.vstack([I(3),I(3)]))/np.sqrt(2)
 def read(M):return b.T@(adj(R)@M@R).real.ravel()
 def diff(v):
  T=np.zeros_like(Y);T[mask]=1j*v/2
  T[e,e]=-np.einsum('ijk,ij->k',w,(Y.conj()*T).real)/Y[e,e]
  DQ=solve_sylvester(Q,Q,-adj(T)@Y-adj(Y)@T)
  F=np.vstack([DQ,T]);H=2*(F@adj(V)+V@adj(F))
  d=np.diag(weights@(-np.imag(H[e+3,e]/B[e+3,e])))
  return read(H+1j*(d@B-B@d))
 return read(B),np.stack([diff(v) for v in I(6)],axis=1)
def clean(x):
 z=chart(x)
 f,G=metric(z[12:])
 return np.r_[z[:6],f,np.linalg.solve(G.T,-z[6:12])]
def tangent(x):
 t=2.e-4
 def df(y):return clean(x+y)-clean(x-y)
 return np.array([(8*df(t*d)-df(2*t*d))/(12*t) for d in I(len(x))]).T
def J(n):return np.kron([[0,1],[-1,0]],I(n))

if __name__ == "__main__":
    print('centre',err(tangent(np.zeros(18))[6:12]-D.T[:6]))
    rng=np.random.default_rng(720)
    out=[]
    for x in .04*rng.normal(size=(32,18)):
     F=tangent(x)
     out.append(err(F@J(9)@F.T-block_diag(J(3),J(6))))
    print('all pairs',max(out))
    assert max(out) < 5.e-9
