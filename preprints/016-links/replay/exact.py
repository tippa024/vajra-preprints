"""Certificates over integers and the cube roots of unity. No fitted numbers."""
from links import *
import sympy as sp
def eq(a,b): assert np.all(np.asarray(a)==b)
eye=lambda k: np.eye(k,dtype=int)
V=V.astype(int)
H=W@W.T+2*L@L.T  # 8 times the protected projector
eq(H@H,8*H)
eq(W.T@W,8*eye(6));eq(L.T@L,4*eye(2));eq(L.T@W,0)
eq(D@W,2*W);eq(D@L,4*L);eq(V@L,0);eq(V@W,W@np.diag([-4]*3+[4]*3))
eq(V@V@V,16*V)
d=cut(D); v=cut(V); P8=cut(H)
C=d@v-v@d
C2=C@C
eq(C2@C2+448*C2+8192*eye(32),1024*P8)
eq(C@P8,0)
assert np.trace(P8)==64
print('odd kernel rank',np.trace(P8)//8,'complement rank',sp.Matrix(C).rank())
assert sp.Matrix(C).rank()==24
print('even first bracket nullity',32-sp.Matrix(cut(D@V-V@D,even)).rank())
# Pairs a+b*w where w^2=-1-w.
def mul(X,Y):
    a,b=X;c,e=Y
    return a@c-b@e, a@e+b@c-b@e
def adj(X):
    a,b=X
    return (a-b).T,-b.T
def sm(*args):
    return tuple(map(sum,zip(*args)))
def sc(t,X):
    return (t*X[0],t*X[1])
id2=(eye(32).astype(object),np.zeros_like(v,dtype=object))
a,b=zip(*[( (1,0),(0,1),(-1,-1))[k%3] for k in np.diag(d)//2])
R=(np.diag(a).astype(object),np.diag(b).astype(object))
S=(32*id2[0]-3*v@v+4*v,8*v.astype(object))
for U,k in ((R,1),(S,32)):
    eq(mul(U,adj(U)),sc(k*k,id2))
Z=mul(mul(R,S),mul(adj(R),adj(S)))
base=32**2
powers=[id2]
for k in range(5): powers.append(mul(powers[-1],Z))
def poly(co):
    return sm(*(sc(int(q)*base**(len(co)-1-i),powers[i]) for i,q in enumerate(co)))
eq(poly([64,33,65,65,33,64]),(324*base**5*P8.astype(object)//8,id2[1]))
eq(poly([-64,95,-127,127,-95,64]),sc(0,id2)) # (z-1) times the quartic
# verify quartic and its four distinct roots on the complement
eq(poly([64,-31,96,-31,64]),(162*base**4*P8.astype(object)//8,id2[1]))
cols=[]
for power in powers[:4]:
    cols.append(sp.Matrix(np.vstack([part@(8*eye(32)-P8) for part in power]).reshape(-1,1)))
assert sp.Matrix.hstack(*cols).rank()==4
print('exact six-path echo, shortest nonnegative polynomial degree five')
U=np.column_stack([W,L])
diag=np.diag([1]*3+[-1]*3+[0,0])
q=diag@diag
eq(-(V@U),4*U@diag)
eq((4*eye(64)-D)@U,2*U@q)
for m, target in [(np.diag(3-bits.sum(axis=1)),8),(V@V,128)]:
    eq(U.T@m@U,target*q)
Ks=[]
for j in range(3):
    b=np.diag(-2*(bits[:,j]-bits[:,5-j]))
    k=U.T@b@U
    eq(k%4,0)
    Ks.append(k//4)   # 2 K_i
eq(sum(k@k for k in Ks),4*q)
for i,k in enumerate(Ks):
    j=(i+1)%3; z=(i+2)%3
    e=np.outer(eye(3)[j],eye(3)[z])
    eq(k[:6,:6],np.kron(np.diag([1,-1]),e+e.T)+np.kron([[0,1],[-1,0]],e-e.T))
    eq(k@k@k,4*k)
    for h in Ks:
        if h is not k: eq(k@h,0)
    eq(2*U.T@np.diag(bits[:,i])@U,8*np.diag([int(a%3!=i) if a<6 else 1 for a in range(8)])-2*k-np.diag([0]*6+[4]*2))
print('J, Q, six signed shifts, and axis projectors exact')
# Gaussian integer computation of all transition metrics.
# F0=sqrt(96)*F has entries in Z[i].
f=sp.Matrix(np.rint(F.real*np.sqrt(96)).astype(int))+sp.I*sp.Matrix(np.rint(F.imag*np.sqrt(96)).astype(int))
ids=[i for i in range(f.rows) if any(f[i,j]!=0 for j in range(4))]
f=f.extract(ids,range(4))
assert (f.H*f).expand()==96*sp.eye(4)
def contract(u):return (f.H*sp.diag(*[int(u[i]) for i in ids])*f).expand()
L1=[contract(t)/96 for t in Fv]
for i in range(3):
    assert 3*L1[i]==-sp.eye(4)
    assert 6*L1[3+i]==-sp.Matrix(np.array(alpha[i].real,int))-sp.I*sp.Matrix(np.array(alpha[i].imag,int))
    for j in range(3):
        assert contract(Fv[i+3]*Fv[j+3])==(128*sp.eye(4) if i==j else sp.zeros(4))
metric=sp.Matrix(6,6,lambda i,j:sp.trace(contract(Fv[i]*Fv[j])/96-L1[i]*L1[j])/4)
assert metric==sp.diag((6*sp.eye(3)-sp.ones(3))/9,sp.Rational(47,36)*sp.eye(3))
print('transition metric eigenvalues',metric.eigenvals())
print('All integer and cyclotomic tests passed.')

for idx in (even,odd):
    q1=cut(D,idx)
    jointdims={}
    for val in np.unique(np.diag(q1)):
        ii=np.flatnonzero(np.diag(q1)==val)
        for tilt in [-4,0,4]:
            candidate=sp.Matrix((cut(V,idx)-eye(32)*tilt)[:,ii])
            dim=len(ii)-candidate.rank()
            if dim:jointdims[(int(val),tilt)]=dim
    print('joint eigenspaces',jointdims)
    assert jointdims==({(4,0):1} if idx is even else {(2,-4):3,(2,4):3,(4,0):2})
