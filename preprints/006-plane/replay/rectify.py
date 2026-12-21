import numpy as np
from scipy.linalg import block_diag
I=np.eye
adj=lambda x:x.conj().T
err=lambda x:abs(x).max()
# Joint edge columns in order (02,03,01,12,23,31) in the aligned +/- basis
L=np.vstack(([[1,1,0,1,0,1],[0,1,1,-1,1,0],[1,0,1,0,-1,-1]],
 1j*np.array([[-1,1,0,1,0,-1],[0,-1,1,1,1,0],[1,0,-1,0,1,-1]])))/2
j=adj(L)@np.diag([1]*3+[-1]*3)@L
e=np.arange(3)
l=np.roll(I(3),-1,axis=0);h=l+I(3);weights=np.vstack((l,h))
w=h[:,None,:]-l[None,:,:]
def sq(m,r):
 z,p=np.linalg.eigh(m)
 return (p*z**r)@adj(p)
def W(B):
 P=(I(6)+B)/2
 return P[3:,:3]@sq(P[:3,:3],-.5)
W0=W(j)
def state(x):
 z=(x[:9]+1j*x[9:]).reshape(3,3)/2
 v=adj(L)@np.vstack((sq(I(3)-adj(z)@z,.5),z))
 return 2*v@adj(v)-I(6)
def chart(x):
 B=state(x);E=B.diagonal().real@weights
 c=B[e+3,e];A=-np.angle(c/j[e+3,e])
 z=(B[e+3,e+3]-B[e,e]).real/2;r=np.hypot(z,abs(c))
 d=(np.arccos((z-E)/r)-np.arccos(z/r))/2
 U=I(6,dtype=complex)
 U[e,e]=U[e+3,e+3]=np.cos(d)
 U[e+3,e]=-np.sin(d)*c/abs(c)
 U[e,e+3]=-U[e+3,e].conj()
 B=U@B@adj(U)
 assert err(B.diagonal().real@weights)<1.e-12
 Z=W(B);t=-np.angle(Z.diagonal()/W0.diagonal())
 y=(np.exp(1j*(w@t))*Z-W0)[~I(3,dtype=bool)]
 return np.r_[A,E,2*y.real,2*y.imag]
def sym(i):
 x=I(9)[i].reshape(3,3);s=x+x.T
 return s.ravel()/np.linalg.norm(s)
b=np.array([sym(i) for i in [0,4,8,1,2,5]]).T
D=block_diag(b,b)
def jac(x):
 t=2.e-4
 def df(y):return chart(x+y)-chart(x-y)
 return np.array([(8*df(t*d)-df(2*t*d))/(12*t) for d in I(18)]).T
def J(n):return np.kron([[0,1],[-1,0]],I(n))

if __name__ == "__main__":
    G=jac(np.zeros(18));T=G[6:]@D
    C=block_diag(I(6),np.linalg.inv(T))
    print('pivot',W0,'reference derivative',err((C@G)[6:12]-D.T[:6]))
    print('alignment',err(T@J(6)@T.T-J(6)))
    rng=np.random.default_rng(437)
    errors=[]
    for x in .08*rng.normal(size=(100,18)):
     F=C@jac(x)
     errors.append(err(F@J(9)@F.T-block_diag(J(3),J(6))))
    print('full bracket error',max(errors))
    assert max(errors) < 5.e-9
