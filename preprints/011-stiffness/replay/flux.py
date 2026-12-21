import numpy as np
from itertools import product
from scipy.linalg import block_diag, expm
from numpy.linalg import norm,eigh,matrix_power as powm
N=6
I=np.eye(N,dtype=int)
states=[(x,E) for x in range(N) for E in product([-1,0,1],repeat=N)
 if np.all(E-np.roll(E,1)==I[x]-I[0])]
d=len(states); print('states',d)
L=np.zeros((d,d))
for a,(x,E) in enumerate(states):
 L[a,a]=(3+E[(x-1)%N]-E[x])/5
 if E[x]>-1:
  b=states.index(((x+1)%N,tuple(E-I[x])))
  L[b,a]=L[a,b]=np.sqrt(2)/5
r,V=eigh(L)
assert abs(r).max()<1+1.e-12
D=(V*np.sqrt(np.maximum(0,1-r*r)))@V.T
S=np.block([[L,D],[D,-L]])
print('L range',r.min(),r.max(),'S² err',norm(S@S-np.eye(2*d)))
R=np.zeros_like(L);B=np.eye(d)
H=np.block([[R,B,R],[B,R,R],[R,R,R]])
def W(eps):
 return block_diag(-B,np.eye(2*d)/3+2j*np.sqrt(2)*S/3)@expm(-1j*eps*H)
def addr(x,ex):return states.index((x,tuple(ex)))
initial=[addr(0,[m]*N) for m in [-1,0,1]]
final=[a for a,(x,E) in enumerate(states) if x==N//2]
for i in final:print('target',states[i])
u=np.sqrt(.5)
inputs=np.array([[0,1,0],[1,0,0],[u,u,0],[u,-u,0],[-1,1,-1],[1,1,1]])
inputs/=norm(inputs,axis=1)[:,None]
OUT=np.zeros((d,len(inputs)))
OUT[initial]=inputs.T
E2=np.array([sum(k*k for k in E) for x,E in states])
def obs(A):
 y=abs(A)**2
 print('success',np.round(y.sum(0),6),'Ptarget',np.round(y[final].sum(0),7),'E²',np.round(E2@y,5))
t=16
for g in (4,8,16,32):
 n=t*g*g
 A=powm(-W(1/g),n)[:d,:d]@OUT
 print(n);obs(A)
print('limit');obs(expm(1j*t*L/(2*np.sqrt(2)))@OUT)
print('darkcheck',norm((np.linalg.matrix_power(L,3)@OUT)[final,4]),norm((np.linalg.matrix_power(L,5)@OUT)[final,4]))
print('peak')
V=np.vstack([OUT,np.zeros((2*d,len(inputs)))])
C=W(.25)
for n in range(1,1025):
 V=C@V
 if n in [128,256,384,512,768,1024]:print(n);obs(V[:d])
# Independent state enumeration, with the article's preparation convention.
arr=powm(-W(.25),384)[np.ix_(final,initial[:2])]
split=-2*(arr.conj().T@arr)[0,1].imag
print('quarter-turn split',split)
assert d==13 and abs(split-.020313672366588)<1e-11
