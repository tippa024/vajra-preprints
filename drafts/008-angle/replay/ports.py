import numpy as np
I=np.eye;d=np.diag
F=d([-1j,1,1,1])@I(4)[[0,3,1,2]]
r=(I(4)[0]+I(4)[1])/np.sqrt(2)
J=[1j*(np.outer(I(4)[0],w)-np.outer(w,I(4)[0])) for w in I(4)[1:]]
for j in range(12):
 b=np.array([np.vdot(r,u@r) for u in J]).real
 assert np.allclose(b,-np.sin(j*np.pi/2)*I(3)[j%3])
 print('house',j+1,np.rint(b))
 r=F@r
assert np.allclose(np.linalg.matrix_power(F,6),d([-1,1,1,1]))
L=np.zeros((4,4));L[0,1]=L[1,0]=1
assert np.allclose(np.linalg.matrix_power(F,3)@J[0]@
                   np.linalg.matrix_power(F,9),-L)
n=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
e=[(n[i]-n[j])/np.linalg.norm(n[i]-n[j]) for i in range(4) for j in range(i)]
R=np.array([np.outer(a,a).ravel() for a in e])
print('edge spectrum',np.linalg.eigvalsh(R@R.T))
rng=np.random.default_rng(7);out=[]
for _ in range(300):
 x=rng.normal(size=(3,3));x=(x+x.T)/2
 a=R@x.ravel()
 out.append(np.linalg.norm(R.T@np.linalg.solve(R@R.T,a)-x.ravel()))
print('recovery',max(out))
