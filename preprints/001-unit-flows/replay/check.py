"""Integer checks. No floating-point linear algebra or outside packages."""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations,permutations,product
from math import prod

if not __debug__:
    raise SystemExit("Run without -O")

def make(n,edges):
    E=sorted({tuple(sorted(e)) for e in edges})
    adj=[[] for _ in range(n)]
    for x,y in E:
        assert x<y
        adj[x].append(y)
        adj[y].append(x)
    assert all(len(a)==3 for a in adj)
    return E,adj

def distance(adj,i,cut=None):
    d={i:0}; q=deque([i])
    while q:
        x=q.popleft()
        for y in adj[x]:
            if y not in d and {x,y}!=cut:
                d[y]=d[x]+1; q.append(y)
    return d

def gram(name,G,poly,girth,mu):
    """Each (a,b,c) represents a + bL + cL^2 with L=B^t B.
    We CHECK the polynomial output by kernel membership, without assuming a spectrum.
    Its restriction to ker B is its constant term, so symmetry proves the projector."""
    edges,adj=G
    n=len(adj);m=len(edges);D=prod(a for a,b,c in poly)
    assert len(distance(adj,0))==n
    assert girth==1+min(distance(adj,x,{x,y}).get(y,10*n) for x,y in edges)
    def B(v):
        out=[0]*n
        for u,(i,j) in zip(v,edges):
            out[i]+=u;out[j]-=u
        return out
    def L(v):
        z=B(v)
        return [z[i]-z[j] for i,j in edges]
    rows=[]
    for s in range(m):
        v=[int(s==i) for i in range(m)]
        for a,b,c in poly:
            w=L(v)
            v=[a*x+b*y+c*z for x,y,z in zip(v,w,L(w))]
        assert B(v)==[0]*n
        rows.append(v)
    norm=rows[0][0]
    assert norm*m==D*(m-n+1) and norm>0
    far=[];ledger=set()
    for i,e in enumerate(edges):
        assert rows[i][i]==norm and sum(t*t for t in rows[i])==D*norm
        total=0
        for j,f in enumerate(edges):
            t=rows[i][j]
            assert t==rows[j][i]
            if i!=j and set(e)&set(f):
                assert abs(t)*2==norm
            elif not set(e)&set(f):
                far.append(Fraction(abs(t),norm))
                total+=t*t
        ledger.add(Fraction(total,norm*norm))
    assert max(far)==mu
    assert ledger=={Fraction(n-4,n+2)}
    print(name,'n =',n,'girth =',girth,'max =',max(far),'disjoint row energy =',ledger.pop(),
          'unordered counts =',', '.join(f'{x}:{y//2}' for x,y in sorted(Counter(far).items())))

def coxeter():
    # Incidence between pairs and partitions into three pairs on six letters.
    pairs=list(combinations(range(6),2))
    parts=[A for A in combinations(range(15),3) if len(set().union(*(pairs[i] for i in A)))==6]
    assert len(parts)==15
    G=make(30,[(i,15+j) for j,A in enumerate(parts) for i in A])
    _,adj=G
    def paths(x,r):
        if r==0:yield tuple(x);return
        for y in adj[x[-1]]:
            if len(x)==1 or y!=x[-2]:
                yield from paths(x+[y],r-1)
    arcs={w for i in range(15) for w in paths([i],5)}
    assert len(arcs)==720
    seed=min(arcs);orbit=set()
    for perm in permutations(range(6)):
        A=[pairs.index(tuple(sorted((perm[x],perm[y])))) for x,y in pairs]
        T=A+[15+parts.index(tuple(sorted(A[i] for i in u))) for u in parts]
        orbit.add(tuple(T[i] for i in seed))
    assert arcs==orbit
    print('Five-arc orbit from pair side:',len(orbit),'(reverse for other side)')
    return G

def benson():
    # E. Weisstein, Tutte 12-Cage, MathWorld, LCF representation.
    shift=[17,27,-13,-59,-35,35,-11,13,-53,53,-27,21,57,11,-21,-57,59,-17]*7
    return make(126,[(i,(i+d)%126) for i,k in enumerate(shift) for d in (1,k)])

if __name__=='__main__':
    quarter=Fraction(1,4)
    gram('K4',make(4,combinations(range(4),2)),[(4,-1,0)],3,0)
    gram('K3,3',make(6,product(range(3),range(3,6))),[(3,-1,0),(6,-1,0)],4,quarter)
    gram('Tutte-Coxeter',coxeter(),[(6,-1,0),(3,-1,0),(5,-1,0),(1,-1,0)],8,quarter)
    gram('Tutte 12-cage',benson(),[(6,-1,0),(3,-1,0),(7,-6,1),(3,-6,1)],12,quarter)
