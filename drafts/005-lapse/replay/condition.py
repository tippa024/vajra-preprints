import sympy as s
I=s.eye(3);E=[I[:,i] for i in range(3)]
axes=[(E[i]+d*E[(i+1)%3])/s.sqrt(2) for i in range(3) for d in (1,-1)]
def dirs(I):
 Z=[I[:,i] for i in range(I.rows)]
 return [a*a.T for a in Z]+[(a*b.T+b*a.T)/s.sqrt(2)
   for i,a in enumerate(Z) for b in Z[i+1:]]
def dot(x,y):return (x.T*y).trace()
def restrict(G,U):
 b=[G*g*G.T for g in U]
 return s.Matrix([[dot(x,y) for y in b] for x in U])
P=[restrict(I-v*v.T,dirs(I)) for v in axes]
J=sum([restrict(t,dirs(s.eye(6))) for t in P],s.zeros(21))
print(s.factor(J.charpoly().as_expr()))
print(sorted([q.evalf() for q in J.eigenvals()]))
# odd matrix on 36 components
A=[s.Matrix.hstack(*(g*v for g in dirs(I))) for v in axes]
Q=sum([s.kronecker_product(a.T*a,p) for a,p in zip(A,P)],s.zeros(36))
print(s.factor(Q.charpoly().as_expr()))
assert J.charpoly().as_poly().count_roots(0,s.Rational(49,100))==0
assert Q.charpoly().as_poly().count_roots(0,s.Rational(1,10))==1
A=s.Matrix.hstack(*(s.Matrix([dot(g,v*v.T) for g in dirs(I)]) for v in axes))
print('normal', (A*A.T).eigenvals())
for p in s.polys.polytools.intervals(Q.charpoly().as_expr(),eps=s.Rational(1,100000)):
 print(p)
