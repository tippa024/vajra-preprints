"""Exact spanning tree enumeration by integer determinants, no third-party dependencies.
Generate graphs up to discovery order, allowing isomorphic duplicates.
For small cases a separate edge-subset enumeration verifies the covariance."""
from itertools import combinations
from fractions import Fraction as F
import sys
if not __debug__:raise SystemExit("Run with assertions enabled")

def graphs(n):
    # Process vertices in order. Every connected graph has a labelling by
    # order of discovery from its first vertex in such a search.
    deg=[0]*n;edges=[]
    def go(i,k):
        if i==n:
            yield tuple(edges)
            return
        if i>=k:return
        count=3-deg[i]
        for new in range(min(count,n-k)+1):
            for old in combinations([j for j in range(i+1,k) if deg[j]<3],count-new):
                targets=old+tuple(range(k,k+new))
                for j in targets:
                    edges.append((i,j));deg[j]+=1
                yield from go(i+1,k+new)
                for j in targets:
                    edges.pop();deg[j]-=1
    yield from go(0,1)

def count_trees(n,E):
    # Bareiss elimination on the grounded Laplacian. Connected iff nonsingular.
    L=[[0]*n for _ in range(n)]
    for u,v in E:
        L[u][u]+=1; L[v][v]+=1; L[u][v]-=1; L[v][u]-=1
    prev=1
    for k in range(n-2):
        x=L[k][k]
        if x==0:return 0
        for i in range(k+1,n-1):
            for j in range(k+1,n-1):
                a=L[i][j]*x-L[i][k]*L[k][j]
                assert a%prev==0
                L[i][j]=a//prev
        prev=x
    return L[n-2][n-2]

def brute(n,E):
    count=0;omit=[0]*len(E);both={}
    for ids in combinations(range(len(E)),n-1):
        c=list(range(n))
        for i in ids:
            x,y=E[i];a=c[x];b=c[y]
            if a==b: break
            c=[b if j==a else j for j in c]
        else:
            count+=1
            missing=set(range(len(E)))-set(ids)
            for j in missing:omit[j]+=1
            for i,j in combinations(sorted(missing),2):
                both[i,j]=both.get((i,j),0)+1
    m=max(omit[i]*omit[j]-count*both.get((i,j),0)
          for i,j in combinations(range(len(E)),2) if set(E[i]).isdisjoint(E[j]))
    return F(m,count**2)

def score(n,E):
    t=count_trees(n,E)
    h={e:count_trees(n,[g for g in E if g!=e]) for e in E}
    best=0
    for e,f in combinations(E,2):
        if not set(e).isdisjoint(f):continue
        c=h[e]*h[f]-t*count_trees(n,[g for g in E if g!=e and g!=f])
        assert c>=0
        best=max(c,best)
    return F(best,t*t)

if __name__=='__main__':
    for n in range(4,int(sys.argv[1] if len(sys.argv)>1 else 10)+1,2):
        target=F(n+2,12*n)**2 if n>4 else F(0)
        smallest=F(1);cnt=0;eq=0
        for E in graphs(n):
            x=score(n,E)
            if n<=8:assert x==brute(n,E)
            assert x>=target,(n,E,x,target)
            cnt+=1
            if x==target:eq+=1
            smallest=min(smallest,x)
        print('n',n,'search leaves',cnt,'minimum',smallest,'bound',target,'equality leaves',eq,flush=True)
