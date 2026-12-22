"""Return contrasts, inversion, phase controls and a conditional speed map."""
import numpy as np
from decimal import Decimal as Q, getcontext
from itertools import combinations
s=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
I=np.eye(2)
def read(V):
 D=np.zeros((4,4))
 for i,j in combinations(range(4),2):
  D[i,j]=D[j,i]=abs(np.linalg.det(V[[i,j]]))**2
 A,B,C=[V.conj().T@(-1j*t[:,None]*V) for t in s.T]
 def diff(L):
  return (np.linalg.norm(I+L)**2-np.linalg.norm(I-L)**2)/8
 d=diff(A@B@C)
 assert abs(d+diff(C@B@A))<2e-14
 P=V@V.conj().T
 assert abs(d+8*(P[0,1]*P[1,2]*P[2,0]).imag)<2e-14
 return d,D

def main():
 rng=np.random.default_rng(1878);e=np.zeros(4)
 for _ in range(10000):
  U=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]
  V=U[:,:2]
  d,D=read(V);w,_=read(U[:,2:])
  t=D.sum(1)/2;G=np.outer(t,t)-D/2
  f=np.exp(-1j*rng.uniform(-3,3,4))
  L=V.conj().T@(f[:,None]*V)
  e=np.maximum(e,[abs(d*d+16*np.linalg.det(D)),abs(d+w),
   abs(np.linalg.det(L)-f@D@f/2),
   abs(np.trace(L.conj().T@L)/2-f.conj()@(G+np.outer(t,t))@f)])
  assert 27*d*d<=1+1e-13
 print('10000 cells: determinant, complement, driven determinant, mean survival',e)
 assert max(e)<2e-13
 for r in (np.ones(3)/np.sqrt(3),np.sqrt([.5,1/3,1/6]),np.sqrt([.5,.5,0])):
  n=s*r;a=np.sqrt(1+n[:,0]);V=np.column_stack((a,(n[:,1]-1j*n[:,2])/a))/2
  d,D=read(V);dc,_=read(V.conj())
  assert abs(d+dc)<2e-14 and abs(d*d-np.prod(r*r))<2e-14
  print('squared contrasts, imbalance',r*r,d)
 getcontext().prec=40
 for eps in (Q('-3e-15'),Q('7e-16')):
  R2=(1+eps)**2
  print('conditional speed shift and signed coupling',eps,(R2-1)/(8*R2-4))
if __name__=='__main__':main()
