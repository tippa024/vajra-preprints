"""Enumerate the 8^3 ordered volume triples, including singular ones."""
import numpy as np
from itertools import product
seed=np.random.default_rng(21223)
tetra=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float).T
idx=np.array(list(product(range(8),repeat=3)))
sg=(idx<4)
S=sg.sum(1)*2-3
def moment(ep,em,B=None):
    X=np.hstack([ep@tetra,em@tetra])[:,idx].transpose(1,0,2)
    W=np.linalg.det(X)**2
    A=ep@ep.T
    C=em@em.T
    J=np.sqrt((W.mean()/6)/(np.linalg.det(A)*np.linalg.det(C)))
    L=lambda F: W@F/W.sum()
    cost=J*(3-L(S*S))
    if B is None: return cost
    # Differentiate without inverting a singular triple.
    dX=(B@X)*sg[:,None,:]
    dW=0
    for j in range(3):
        Y=X.copy()
        Y[:,:,j]=dX[:,:,j]
        dW+=2*np.linalg.det(X)*np.linalg.det(Y)
    M=lambda F: dW@F/W.sum()
    dcost=cost*(.5*M(np.ones_like(S))-np.trace(B))-J*(M(S*S)-L(S*S)*M(np.ones_like(S)))
    gp,gm=map(np.linalg.inv,(A,C))
    K=np.linalg.solve(gp+gm,gp-gm)
    Q=np.trace(K@K)-np.trace(K)**2
    w=np.linalg.eigvals(np.linalg.solve(C,A)).real
    RV=2*np.sqrt(np.prod(w))/(1+np.prod(w))
    rr=np.prod(2*np.sqrt(w)/(1+w))
    x=.37
    return np.array([abs(W.mean()-6*np.linalg.det((A+C)/2))/W.mean(),
                     abs(np.sqrt(np.linalg.det((gp+gm)/2))/J-1),
                     abs(L(S)+K.trace()),abs(L(S*S)-L(S)**2-3+np.trace(K@K)),
                     abs(3-L(S*S)-Q),abs(L((S*S==9))*4-rr/RV),
                     abs(L(np.exp(x*S))-np.linalg.det(np.cosh(x)*np.eye(3)-np.sinh(x)*K)),
                     abs(dcost-(moment((np.eye(3)+1e-5*B)@ep,em)-moment((np.eye(3)-1e-5*B)@ep,em))/2e-5)])
def E():
    U=np.linalg.qr(seed.normal(size=(3,3)))[0]
    R=np.linalg.qr(seed.normal(size=(3,3)))[0]
    return U@np.diag(np.exp(seed.uniform(-.4,.4,3)))@R
Y=np.array([moment(E(),E(),seed.normal(size=(3,3))/3) for _ in range(256)])
print("Volume, Jacobian, mean, variance, Q, binary overlap, MGF, endpoint variation")
print(Y.max(axis=0))
assert Y[:,:7].max()<1.e-12 and Y[:,7].max()<1.e-7
