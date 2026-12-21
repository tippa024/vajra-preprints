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
    if normalized:
        # Fourth-order correction in powers of Q, exact here since D|0>=0.
        direct=-sum(r*f**4 for _,_,f,r in jumps)/(24*n)
        relax=-np.sum(abs(V[:,1:].conj().T@DD@rest)**2/eig[1:])/4
        quartic=direct+relax
        chi=-24*M*quartic
        assert chi>=1/k**2-1e-12
        assert abs(chi-(np.sum(w**3)-24*M*relax))<1e-11
        # Independent symmetric finite-difference probe at fixed size.
        def probe(Q):
            return (delta(Q)-eig[0]-Q**2/(2*M))/Q**4
        extrap=(4*probe(.05)-probe(.1))/3
        assert abs(quartic-extrap)<1e-7,(k,quartic,extrap)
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

if __name__=='__main__':
    # Equal quadratic terms at M=9m. Check the signs directly, without
    # expanding energies in powers of momentum, for one- and two-body bands.
    edges=np.array([e+s*f for i,e in enumerate(np.eye(3))
                    for f in np.eye(3)[i+1:] for s in (1,-1)])/np.sqrt(2)
    axis=np.array([1.,0.,0.]); diagonal=np.ones(3)/np.sqrt(3)
    for k in (1,2):
        M=float(k); m=M/9
        def gap(p):
            return .5*k*k/M*np.sum(1-np.cos(edges@p/k))
        def charged(p):
            r=np.mean(1-np.cos(p))
            return np.sqrt(np.sum(np.sin(p)**2)/9+(m+r*r/4)**2)
        a=.01*axis; b=.01*diagonal
        assert gap(b)<gap(a) and charged(b)>charged(a)
        assert np.isclose((gap(b)-gap(a))*1e8,-1/(144*M*k*k),rtol=.0001)
        assert np.isclose((charged(b)-charged(a))*1e8,1/(81*m),rtol=.001)
