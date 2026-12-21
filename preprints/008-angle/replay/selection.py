import numpy as np
rng=np.random.default_rng(45)
def step(p):
 x=p*(1-p)**2
 return x/x.sum(axis=-1,keepdims=True)
def route(x):
 a,b,c=x.T
 return np.array([[0,a,b,c],[a,0,c,b],[b,c,0,a],[c,b,a,0]]).astype(float)
T=np.array([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])/2
p=rng.dirichlet([1,1,1],10000);q=step(p)
delta=np.ptp(q,axis=1)-(1-3*p.min(1)**2)*np.ptp(p,axis=1)
assert delta.max()<1e-12 and (q.min(1)-p.min(1)).min()>-1e-12
for x in p:
 g=-4*route(x)
 assert np.allclose(T.T@g@T,np.diag(np.r_[-4,4-8*x]),rtol=0,atol=1e-12)
print('10000 spectrum, range and minimum checks; max excess',delta.max())
for start in [[.76,.19,.05],[.10,.899,.001],[.60,.30,.10]]:
 p=np.array(start);print('start',p)
 for n in range(42):
  if n<6 or n in [10,20,40]:print(n,p,1-2*p.max(),2*np.ptp(p))
  p=step(p)
 assert np.ptp(p)<1e-10
