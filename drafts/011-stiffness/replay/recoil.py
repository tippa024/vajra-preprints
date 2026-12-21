"""Reproduce row coefficients, exact droplet band and mobility tests.
Python >=3.10, NumPy, SciPy. Run python recoil.py. No input files.
All recoil ratios refer to the leading isolated-run effective operator.
"""
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

def coefficients(b=2.5, w=.75):
    # Direct four-state blocks and 16-state resolvents.
    bit = list(product([0,1],repeat=2))
    X = np.array([[0.,1],[1,0]])
    I = np.eye(2)
    H, e, g = {}, {}, {}
    for p,q in bit:
        H[p,q] = np.diag([(4*q+1)*c+d+(p+(1^q^c)+d-1)**2
                           for c,d in bit])+b*np.kron(X,I)+w*np.kron(I,X)
        y,v=np.linalg.eigh(H[p,q])
        e[p,q],g[p,q]=y[0],v[:,0]
    d=e[0,1]+e[1,0]-2*e[0,0]
    G=np.linalg.inv((d+e[0,0])*np.eye(4)-H[0,0])+np.linalg.inv(e[0,0]*np.eye(4)-H[1,1])
    J=(g[0,0]@g[0,1])*(g[1,0]@g[0,0])*(g[0,1]@G@g[1,0])
    def W(p,r):
        v=np.kron(g[p,0],g[0,r])
        D=(e[p,0]+e[0,r])*np.eye(16)-np.kron(H[p,1],np.eye(4))-np.kron(np.eye(4),H[1,r])
        return v@np.linalg.solve(D,v)
    U=W(1,1)-W(1,0)-W(0,1)+W(0,0)
    return d,J,U

d,J,U=coefficients()
t=-J
assert U<2*J<0
h=np.arccosh(U/(2*J))

def gap_factors(k,Q,h=h):
    j=np.arange(k+1)
    return (np.exp(1j*Q)*np.sinh((k-j)*h)+np.sinh(j*h))/np.sinh(k*h)

def band(k,Q):
    return k*U+2*t*np.sinh(h)*(np.cosh(k*h)-np.cos(Q))/np.sinh(k*h)

def ratio(k,h=h):
    return k*np.sinh(h)/np.sinh(k*h)

def extra(k,h=h):
    return np.sum(1/np.tanh(np.arange(1,k)*h))/np.tanh(k*h/2)-(k-1)

def matrix(k,Q,stop):
    """Direct relative-coordinate fibers, zero boundary beyond each gap cutoff."""
    states=list(product(range(stop+1),repeat=k-1))
    index={s:i for i,s in enumerate(states)}
    rows,cols,amps=[],[],[]
    for i,s in enumerate(states):
        rows.append(i);cols.append(i);amps.append(U*s.count(0))
        for p in range(k):
            for step in (-1,1):
                r=list(s)
                if p>0: r[p-1]+=step
                if p<k-1: r[p]-=step
                if tuple(r) not in index: continue
                rows.append(i);cols.append(index[tuple(r)])
                amps.append(J*np.exp(1j*step*Q*(p==0)))
    A=coo_matrix((amps,(rows,cols)),shape=(len(states),len(states))).tocsr()
    assert np.max(np.abs((A-A.getH()).data),initial=0)<1e-12
    return A

if __name__=='__main__':
    print('d*, J, U, gamma:',d,J,U,h)
    print('k, E_k(0), recoil/free, mean excess span, mean open gaps, median-twist bound on ratio')
    for k in (1,2,3,4,5,6,8,10,12,16,20):
        a=gap_factors(k,0).real
        p=a[1:-1]**2
        c=a[:-1]*a[1:]
        weights=(1/c)/sum(1/c)
        assert abs(k/sum(1/c)/ratio(k)-1)<5e-13
        assert abs(k*np.sum(c*weights**2)/ratio(k)-1)<5e-13
        # First-order phase in the exact eigenvector is the optimal weighted center.
        bphase=np.sinh((k-np.arange(k+1))*h)/np.sinh(k*h)/a
        assert np.max(abs(weights+np.diff(bphase)))<5e-13
        extra_sum=np.sum(p/(1-p))
        assert abs(extra_sum-extra(k))<5e-13
        # For a twist on x_m, only left/right moves when adjacent gaps are open.
        # Ground-state amplitude products give exactly k a_{m-1} a_m.
        m=(k+1)//2
        upper=k*a[m-1]*a[m]
        assert ratio(k)<=upper+1e-12
        print(k,*['%.11g'%z for z in (band(k,0),ratio(k),extra_sum,p.sum(),upper)])
        for Q in (0.,.231,1.26,2.8):
            aq=gap_factors(k,Q)
            assert np.max(np.abs(aq[1:-1]),initial=0.)<1
            assert np.max(abs(J*(aq[:-2]+aq[2:])-U*aq[1:-1]),initial=0.)<1e-12
            E=(k-1)*U+J*(np.exp(-1j*Q)*aq[1]+aq[-2])
            assert abs(E-band(k,Q))<1e-12
        if k>=2:
            assert all(band(l,0)+band(k-l,0)>band(k,0) for l in range(1,k))
    print('Truncated-gap direct diagonalisation (k, cutoff, Q, dimension, |error|)')
    for k,stop in [(2,14),(3,9),(4,8),(5,6)]:
        for Q in (0.,.761):
            A=matrix(k,Q,stop)
            E=eigsh(A,k=1,which='SA',tol=1e-13,v0=np.ones(A.shape[0]),return_eigenvectors=False)[0]
            err=abs(E-band(k,Q))
            print(k,stop,Q,A.shape[0],'%.4g'%err)
            assert err<1e-10
    print('Dissolution limit (k, exact product at gamma=1e-4, limiting coefficient)')
    for k in (2,3,5,9):
        product_test=(1-ratio(k,1e-4))*extra(k,1e-4)
        limit=(k*k-1)*np.sum(1/np.arange(1,k))/(3*k)
        print(k,product_test,limit)
        assert abs(product_test/limit-1)<1e-6
