"""Integer sector checks, wave calibration and finite-count asymptotics.
Python 3 and SymPy. Run python count_check.py with assertions enabled.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, sqrt, log, pi, asin, exp
import sympy as sp

def sector(N, a, b):
    """C_N(a,b,-a-b) by grouped binomial coefficients, with exact term ratios."""
    if N < a+b:
        return 0
    term = comb(N, a+b) * comb(N, a)
    total = term
    for n in range(a, N-b):
        num = (N-n-b)*(N-n)*(2*n+b+1)*(2*n+b+2)
        den = (n+b+1)*(n+1)*(n-a+1)*(n+a+b+1)
        term, rem = divmod(term*num, den)
        assert rem == 0
        total += term
    return total

def check():
    assert __debug__
    zero = (0,0,0)
    steps = [tuple(int(i==r)-int(j==r) for r in range(3))
             for i,j in product(range(3), repeat=2)]
    seen = group = deletes = 0
    prev = Counter({zero:1})
    for N in range(1,41):
        now = Counter()
        for (x,y,z),m in prev.items():
            for u,v,w in steps:
                now[x+u,y+v,z+w] += m
        assert sum(now.values()) == 9**N
        for d,c in now.items():
            if d != zero:
                assert 0 <= prev[d]*now[zero] < c*prev[zero]
                seen += 1
        for a in range(N+1):
            for b in range(N-a+1):
                assert sector(N,a,b) == now[a,b,-a-b]
                group += 1
        A = sum(comb(N,j)**2*comb(2*j,j) for j in range(N+1))
        assert now[zero] == A
        A1 = sector(N+1,0,0)
        assert A1 == 3*A + 6*now[1,-1,0]
        assert Q(prev[1,-1,0]*A,prev[zero]*now[1,-1,0]) == (
            Q(A,prev[zero])-3)/(Q(A1,A)-3)
        if N <= 10:
            # Factorial weighting at fixed difference, independent of the recurrence.
            counts = {(i,j,N-i-j): comb(N,i)*comb(N-i,j)
                      for i in range(N+1) for j in range(N-i+1)}
            for k in range(3):
                lhs = Counter()
                for p,x in counts.items():
                    for q,y in counts.items():
                        lhs[tuple(i-j for i,j in zip(p,q))] += x*y*p[k]*q[k]
                for d in now:
                    assert lhs[d] == N*N*prev[d]
                    deletes += 1
        prev = now
    print("strict calibrated bounds:",seen,"grouped coefficients:",group,
          "deletion moments:",deletes,"root identities: 40")
    print("N, N h m for a single root, target",sqrt(3/8))
    err = 1
    for N in (32,128,512,2048,8192):
        x,y,z = [sector(n,0,0) for n in (N-1,N,N+1)]
        R = (Q(y,x)-3)/(Q(z,y)-3)
        val = N*asin(sqrt(float(1-R)))/2
        print(N,round(val,11))
        assert abs(val-sqrt(3/8)) < err
        err = abs(val-sqrt(3/8))
    assert err < 1e-4
    # Tilted lattices from the two shapes. The second arm may be exchanged.
    for label,P,T,a,b,L in [('A',(4,2,1),(1,2,4),3,0,7),
                            ('B',(1,2,2),(2,1,1),3,3,20)]:
        p = [Q(x,sum(P)) for x in P]
        q = [Q(x,sum(T)) for x in T]
        assert sorted([L*(x-y) for x,y in zip(p,q)]) == sorted([a,b,-a-b])
        g = p[0]*q[0]
        J = 3*(p[0]*p[1]*p[2]+q[0]*q[1]*q[2]+g*(1-3*g))
        W = [(p[i]*p[i-1]+q[i]*q[i-1]) for i in range(3)]
        assert J == 3*sum(W[i]*W[i-1] for i in range(3))
        I = sum(x*log(3*x) for x in p+q)
        print("shape",label,"J",J,"N, exact count / saddle approximation")
        err = 1
        for k in (5,20,80,320):
            N = k*L
            C = sector(N,k*a,k*b)
            ratio = exp(log(C)-N*(log(9)-I))*2*pi*N*sqrt(float(J/3))
            print(N,round(ratio,10))
            assert abs(ratio-1) < err
            err = abs(ratio-1)
        assert err < 0.0002

def angular():
    x = sp.symbols("x")
    def poly(f):
        return sp.series(f,x,0,10).removeO().expand()
    coeff = []
    for z in [(x,0,-x),tuple(i*x/sp.sqrt(3) for i in (2,-1,-1))]:
        A = sum(sp.exp(i) for i in z)
        B = sum(sp.exp(-i) for i in z)
        g = poly(1/(A*B))
        vol = poly(A**(-3)+B**(-3))
        J = poly(3*(vol+g-3*g*g))
        P = poly(sp.log(9*J/4)/2)
        print("half log relative J",P)
        coeff.append(P)
    assert coeff[0] == -x**2/3+x**4/72+19*x**6/6480-727*x**8/362880
    assert coeff[1]-coeff[0] == 7*x**6/1080-53*x**8/11340
if __name__ == "__main__":
    check()
    angular()
    print("All finite-count checks passed.")
