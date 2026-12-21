from sympy import Rational, sqrt, simplify, pi
# x = twice the real part of a group element
phi=(1+sqrt(5))/2
classes=[(0,30)]+[(s*x,m) for s in [-1,1] for x,m in
                    [(2,1),(1,20),(phi,12),(phi-1,12)]]
d=[0]*31
for x,m in classes:
    p,q=0,1
    for k in range(31):
        d[k]+=m*q
        p,q=q,simplify(x*q-p)
d=[simplify(x*Rational(1,120)) for x in d]
assert d[:13]==[1]+[0]*11+[1]
print([(k,(k+1)*v) for k,v in enumerate(d) if v])
print(float(pi*sqrt(168)/5))
assert [(k,(k+1)*v) for k,v in enumerate(d) if v]==[(0,1),(12,13),(20,21),(24,25),(30,31)]
