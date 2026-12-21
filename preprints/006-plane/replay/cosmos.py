import numpy as np
from rectify import L, sq, I, adj, err
from inverse import rebuild
from standing import clean, metric
# Use the six orthonormal shape components in order 11,22,33,12,13,23.
one=np.ones(3);G=I(3)-np.ones((3,3));Gi=np.linalg.inv(G)
def encode(q,v,A,E):
 a=np.exp(q-q.sum()/2);p=2*(v+v.sum())/a
 goal=np.r_[a-1,np.zeros(3)]
 X=np.zeros(6)
 for _ in range(10):
  f,J=metric(X)
  if err(f-goal)<2.e-14:break
  X+=np.linalg.solve(J,goal-f)
 assert err(f-goal)<2.e-14
 return rebuild(np.r_[A,E,-J.T@np.r_[p,np.zeros(3)],X])
def decode(S):
 M=L@S@adj(L)
 z=M[3:,:3]@sq((I(3)+M[:3,:3])/2,-.5)/2
 Y=clean(np.r_[2*z.real.ravel(),2*z.imag.ravel()])
 assert err(Y[9:12])+err(Y[15:])<1.e-8
 a=Y[6:9]+1
 q=np.log(a)-np.log(a).sum()
 return q,Gi@(a*Y[12:15])/2-(Gi@one)*(a@Y[12:15])/4,Y[:3],Y[3:6]
def tick(S,t):
 q,p,A,E=decode(S)
 r=np.exp(-q[0]);u=-p[0]*r
 w=np.hypot(p[0],E[0]/(2*r))
 c=np.cosh(w*t);s=np.sinh(w*t)/w
 R=c*r+s*u;d=-(w*w*s*r+c*u)/R
 z=q+t*p;z[0]=-np.log(R);z[1:]+=q[0]+t*p[0]-z[0]
 v=p.copy();v[0]=d;v[1:]+=p[0]-d;A[0]+=4*(p[0]-d)/E[0]
 return encode(z,v,A,E)
D0=.036;k0=D0/2
S0=encode(np.zeros(3),np.array([0,1.5,2/3])*k0,np.zeros(3),[D0,0,0])

if __name__ == "__main__":
    S=S0;out=[]
    for n in range(101):
     t=n*.05;q,v,A,E=decode(S)
     expected=np.array([0,1.5,2/3])*k0*t+np.log(np.cosh(k0*t))*np.array([-1.,1.,1.])
     out.append([err(q-expected),abs(v@G@v+.5*E[0]**2*np.exp(2*q[0])),
       err(S@S-I(6)),err(E-[D0,0,0]),abs(A[0]-2*np.tanh(k0*t))])
     if n%25==0:print(t,q,v,A[0])
     if n<100:S=tick(S,.05)
    print('errors',np.max(out,0))
    print('one vs many',err(S-tick(S0,5)))
    for n in range(100):S=tick(S,-.05)
    print('round trip',err(S-S0))
    assert np.max(out) < 5.e-11
    assert err(S-S0)<5.e-11
