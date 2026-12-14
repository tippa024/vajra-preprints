"""Exact finite witnesses for Preprint 004. Python 3, standard library only."""
from itertools import combinations
from fractions import Fraction as F


def incidence_and_triangles(n):
    edges = list(combinations(range(n), 2))
    B = [[int(v == j)-int(v == i) for (i,j) in edges] for v in range(n)]
    triangles = []
    for i,j,k in combinations(range(n), 3):
        triangles.append([int(e in ((i,j),(j,k)))-int(e == (i,k)) for e in edges])
    return B, triangles


def rank(rows):
    a = [list(map(F,row)) for row in rows]
    r = 0
    for j in range(len(a[0])):
        for i in range(r, len(a)):
            if a[i][j]:
                a[i], a[r] = a[r], a[i]
                break
        else:
            continue
        for i in range(r+1,len(a)):
            if a[i][j]:
                f = a[i][j] / a[r][j]
                a[i] = [x-f*y for x,y in zip(a[i],a[r])]
        r += 1
    return r


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def transpose(a):
    return list(zip(*a))


def verify_columns(n):
    B, U = incidence_and_triangles(n)
    m = len(B[0])
    assert all(dot(row, tri) == 0 for row in B for tri in U)
    rb, ru = rank(B), rank(U)
    assert rb == n-1 and ru == m-n+1 and rb+ru == m
    D, P = transpose(B),transpose(U)
    q = F(n-2,2)
    for i in range(m):
        for j in range(m):
            d, p = dot(D[i],D[j]), dot(P[i],P[j])
            assert d+p == n*int(i==j)
            # U' = U / sqrt(q) and attenuation ratio q
            if i == j:
                assert d == p/q == 2
            else:
                assert d+q*(p/q) == 0
    print(f'K{n}   links={m:2d}  ranks={rb}+{ru}  ratio={q}')


def response(x,C,U,g):
    sig = {}
    for e,a in enumerate(g):
        occupied = (x>>e)&1
        terminal = x^(1<<e)
        for slot,row in enumerate(C if occupied else U):
            if row[e]:
                key = (occupied,terminal,slot)
                assert key not in sig
                sig[key] = a*row[e]
    return sig


def binary_test(name,C,U,g):
    m = len(g)
    r,s = rank(C),rank(U)
    assert all(len(row)==m for row in C+U)
    R4 = [[dot(c,u) for u in U] for c in C] # 4 times normalized return
    assert rank(R4)==r+s-m
    deg = [sum(abs(x) for x in c) for c in C]
    assert sum(dot(row,row) for row in R4)==sum(k*(3-k) for k in deg)
    if m==5:
        assert sum(dot(row,row) for row in R4)==4
    T = 2*sum(x*x for x in g)
    columns = [response(x,C,U,g) for x in range(1<<m)]
    nentries = 0
    for i,a in enumerate(columns):
        for j,b in enumerate(columns):
            assert sum(x*b.get(k,0) for k,x in a.items()) == T*int(i==j)
            nentries += 1
    # Direct checks of the signed probes across occupied and disjoint edge pairs.
    for e,f in combinations(range(m),2):
        a,b = columns[1<<e],columns[1<<f]
        common = {(key[0],key[1]) for key in a.keys() & b.keys()}
        assert common.issubset({(1,0),(0,(1<<e)+(1<<f))})
        for sign in (-1,1):
            assert sum((a.get(k,0)+sign*b.get(k,0))**2 for k in a.keys()|b.keys()) == 2*T
    print(f'{name}   words={1<<m}   Gram entries={nentries}   T={T}   ranks={r}+{s}   excess={r+s-m}')
    return r+s-m


def exponent_probes(C,U):
    a,b = (response(x,C,U,[1]*6) for x in (1,2))
    keys = a.keys()|b.keys()
    signs = {}
    for p in (1,2,3,4,5):
        total = sum(abs(a.get(k,0)+sign*b.get(k,0))**p for k in keys for sign in (-1,1))
        baseline = 2*sum(abs(x)**p for x in [*a.values(),*b.values()])
        delta = total-baseline
        assert (delta>0)-(delta<0) == (p>2)-(p<2)
        signs[p] = delta
    print('Adjacent signed-pair residuals by p',signs)


def cycle_rival():
    B = [[-1,0,0,1],[1,-1,0,0],[0,1,-1,0],[0,0,1,-1]]
    U = [[1]*4,[1]*4]  # equivalent to a row of sqrt(2) in power and span
    assert rank(B)+rank(U)==4
    cols = [response(x,B,U,[1]*4) for x in range(16)]
    assert all(sum(v*v for v in a.values())==8 for a in cols)
    a,b = cols[1],cols[4]
    delta = sum((a.get(k,0)+b.get(k,0))**2 for k in a.keys()|b.keys())-16
    assert delta==4
    print('Four-cycle rival   words=16   excess=0   disjoint plus contrast error=+4')


def infinite_rival():
    b = F(1)
    for j in range(1,101):
        assert b==F(3,5)*(1-(-F(2,3))**j)
        next_b = 1-F(2,3)*b
        assert next_b>0 and 2*b+3*next_b==3
        b = next_b
    print('K5 unbounded counter   first 100 exact gains squared satisfy recurrence, all positive')


if __name__=='__main__':
    for n in range(3,11):
        verify_columns(n)
    C,U = incidence_and_triangles(4)
    assert binary_test('K4 unit',C,U,[1]*6)==0
    assert binary_test('K4 gains',C,U,[1,2,3,4,5,6])==0
    assert binary_test('K4 minus edge 01',[r[1:] for r in C],[r[1:] for r in U],[1]*5)==1
    exponent_probes(C,U)
    cycle_rival()
    infinite_rival()
    print('PASS')
