"""Reconstruct mass eigenvalues without a supplied waiting law, from a synthetic grid only."""
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial import Polynomial
from scipy.linalg import eigh
# Distinct, overlapping distributions. The resolver only receives the data array.
def grid(n):
    t,w=roots_legendre(n)
    return (2.1+2*t,2*w)
def simulator(x,y):
    out=np.zeros((len(x),len(y)))
    # no rate supplied to the resolver
    for mass,times,weights in [
     (.45,[.24, .8, 1.8],[.02, .35, .21]),
     (1.,[.55,.8,1.5],[.18,.4,.32]),
     (1.7,[.35,.55,1.],[.13,.35,.51])]:
        for t,a in zip(times,weights):
            out+=a/t**2*np.exp(-x[:,None]*mass**2*t-y[None,:]/t)
    return out
def testfunctions(n):
    x,w=grid(n)
    p=Polynomial([1,0,-1])**7
    return np.array([w*p.deriv(k)((x-2.1)/2)/2**k for k in range(7)])
def resolve(data,rank=3):
    H=testfunctions(len(data))
    m=np.diag(H@data@H.T).copy()
    m/=m[0]
    a=np.add.outer(np.arange(rank),np.arange(rank))
    w=eigh(m[a+1],m[a],eigvals_only=True)
    probs=np.linalg.solve(w**np.arange(rank)[:,None],m[:rank])
    err=abs(probs@w**6-m[6])/m[6]
    return np.sqrt(w),probs,err
if __name__=='__main__':
    for N in [16,24,32,64]:
        x,t=grid(N)
        data=simulator(x,x)
        got,p,err=resolve(data)
        print('grid',N,'estimate',got,'max error',max(abs(got-[.45,1.,1.7])),'out-of-sample moment error',err)
    assert max(abs(got-[.45,1.,1.7]))<2.e-5 and err<1.e-4
    print('positive integrated proportions',p)
    # Reduced cells with perturbed amplitudes.
    for noise in (1.e-12,1.e-10,1.e-8):
        rng=np.random.default_rng(55234)
        mistakes=[]
        for _ in range(100):
            noisy=data*(1+noise*rng.normal(size=data.shape))
            got,_,_=resolve(noisy)
            mistakes.append(max(abs(got-[.45,1.,1.7])))
        print(noise,'median maximum error',np.median(mistakes))
