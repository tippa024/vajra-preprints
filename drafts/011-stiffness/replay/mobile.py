"""Finite-density binary-gaps model. Python >=3.10 + NumPy. Run python mobile.py.
Units hbar = a = c = m0 = 1. B is the binding energy per link.
"""
from itertools import product
import numpy as np

def fiber(k, B, normalized=True):
    bits=list(product((0,1),repeat=k-1))
    ids={s:j for j,s in enumerate(bits)}
    d=np.array([(j>0)+(j<k-1) for j in range(k)])
    mu=1-B*d/2
    M=mu.sum()
    assert abs(M-(k-B*(k-1)))<1e-13 and min(mu)>0
    w=mu/M
    rates=(2.**d if normalized else np.ones(k))/(2*mu)
    n=len(bits)
    L=np.zeros((n,n))
    D=np.zeros((n,n),complex)
    DD=np.zeros((n,n))
    jumps=[]
    for ix,state in enumerate(bits):
        for i in range(k):
            for s in [-1,1]:
                z=list(state)
                if i>0: z[i-1]+=s
                if i<k-1: z[i]-=s
                if tuple(z) not in ids: continue
                iy=ids[tuple(z)]
                r=rates[i]
                L[ix,ix]+=r
                L[ix,iy]-=r
                D[ix,iy]-=1j*s*w[i]*r
                DD[ix,iy]+=r*w[i]**2
                jumps.append((ix,iy,s*w[i],r))
    for A in [L,D,DD]: assert np.allclose(A,A.conj().T)
    rest=np.ones(n)/np.sqrt(n)
    assert np.linalg.norm(L@rest)<1e-12
    drift=np.linalg.norm(D@rest)
    # Ground-state perturbation, including the vector relaxation term.
    eig,V=np.linalg.eigh(L)
    assert abs(eig[0])<1e-11
    if k>1: assert eig[1]>1e-9
    curv=rest@DD@rest-2*np.sum(abs(V[:,1:].conj().T@D@rest)**2/eig[1:])
    def delta(Q):
        T=L.astype(complex)
        for ix,iy,f,r in jumps:
            T[ix,iy]-=r*np.expm1(1j*f*Q)
        assert np.allclose(T,T.conj().T)
        return np.linalg.eigvalsh(T)[0]
    step=0.02
    numeric=(16*delta(step)-delta(2*step)-15*eig[0])/(6*step**2)
    if normalized:
        assert drift<1e-12 and abs(M*curv-1)<1e-11 and abs(M*numeric-1)<1e-7
    if normalized and k<=3:
        # Fourth-order correction in powers of Q, exact here since D|0>=0.
        direct=-sum(r*f**4 for _,_,f,r in jumps)/(24*n)
        relax=-np.sum(abs(V[:,1:].conj().T@DD@rest)**2/eig[1:])/4
        quartic=direct+relax
        if k==1: assert abs(quartic+1/24)<1e-12
        if k==2: assert abs(quartic+1/(96*M))<1e-12
        if k==3 and B==0: assert abs(quartic+1/432)<1e-12
        print('  quartic k, direct, response, sum:', k,direct,relax,quartic)
    return (M,drift,M*curv,M*numeric)

if __name__=='__main__':
    print('Units a=hbar=c=m0=1')
    print('Binding, k, M, norm of first derivative on rest state, M E_second, finite difference, without 2^d factor')
    for B in (0., .25, .8):
        for k in range(1,10):
            v=fiber(k,B)
            ctrl=fiber(k,B,False)
            print(B,k,*['%.12g'%x for x in v+(ctrl[2],)])
