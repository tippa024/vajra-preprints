"""Independent tests in the single cosine band. No imports from bands.py."""
from collections import defaultdict
from itertools import combinations
from math import pi, prod
import numpy as np

def edge_moments(ell):
    # On an interval well inside the momentum grid the integer skew operator
    # T_+ - T_- equals 2i times the sine. Norm squares give its even moments.
    p=16*ell+1
    start = ((1<<p)-1)<<(8*ell)
    states={start:1}
    for k in range(1,5):
        out=defaultdict(int)
        for word,amp in states.items():
            for r in (ell,-ell):
                candidates=word & ~(word>>r if r>0 else word<<(-r))
                while candidates:
                    origin=candidates&(-candidates)
                    candidates-=origin
                    dest=origin<<r if r>0 else origin>>(-r)
                    # Parity of occupied indices strictly between the two.
                    mask=max(origin,dest)-2*min(origin,dest)
                    sign=(-1 if (mask&word).bit_count()%2 else 1)*(1 if r>0 else -1)
                    out[word^origin^dest]+=amp*sign
        states={w:v for w,v in out.items() if v}
        assert sum(v*v for v in states.values())==prod(range(1,2*k,2))*(2*ell)**k
    print('exact sine moments 2,4,6,8 passed for harmonic',ell)

def photograph():
    n=12
    x=np.arange(n)
    prob=[]
    currents=[]
    for sign in (1,-1):
        k=2*pi*sign*np.array([0,1,2])/n
        V=np.exp(1j*x[:,None]*k)/np.sqrt(n)
        prob.append([abs(np.linalg.det(V[list(s)]))**2 for s in combinations(x,len(k))])
        currents.append(np.sin(k).sum()/n)
    assert np.isclose(sum(prob[0]),1) and np.allclose(prob[0],prob[1],atol=1e-14,rtol=0)
    assert currents[0]>0 and currents[1]==-currents[0]
    print(len(prob[0]),'occupation words, currents', *currents)

def test(n,ell):
    # Filled momenta [0,pi/2] including both ends, so P/N -> 1/4.
    # Compute the finite characteristic function directly from occupied orbitals.
    x=np.arange(n)
    chi=2*pi*ell*x/n
    V=np.exp(2j*pi*x[:,None]*np.arange(n//4+1)/n)/np.sqrt(n)
    zstar=1.3932490753255886
    tau=n*zstar/(pi*ell)
    alpha=1.
    Q=np.exp(-1j*alpha*np.cos(chi))[:,None]*V
    energy=lambda X: -np.vdot(X,np.roll(X,1,axis=0)).real
    cost=energy(Q)-energy(V)
    U=np.fft.ifft(np.exp(1j*tau*np.cos(2*pi*x/n))[:,None]*np.fft.fft(Q,axis=0),axis=0)
    M=np.sin(chi)[:,None]*U
    mean=np.vdot(U,M).real
    var=np.vdot(M,M).real-np.linalg.norm(U.conj().T@M)**2
    expected=-ell*alpha*np.sin(zstar)**2
    ratio=tau*cost*var/mean**2
    errs=[]
    for t in (.2,.5,1.):
        phi=np.linalg.det(U.conj().T@(np.exp(1j*t*np.sin(chi))[:,None]*U))
        errs.append(abs(phi-np.exp(1j*t*expected-ell*t*t/4)))
    print(f'N={n}, ell={ell}, ratio={ratio:.8f}, largest characteristic error={max(errs):.7g}')
    return ratio, max(errs)

if __name__=='__main__':
    photograph()
    for ell in (1,2,3,5):
        edge_moments(ell)
        small=test(256,ell)
        big=test(1024,ell)
        assert abs(big[0]-.37110294344)<.03 and big[1]<small[1] and big[1]<.05
    print('PASS')
