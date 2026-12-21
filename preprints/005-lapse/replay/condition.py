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

# Check the whole spectrum of the even map, including multiplicities.
x = s.Symbol('x')
expected = ((x-3)**3*(x-2)**2*(x-1)**3*(2*x-1)**2*(4*x-13)
            *(4*x-7)**3*(4*x-5)**3*(16*x**2-54*x+41)**2)
assert J.charpoly(x).as_poly() == s.Poly(expected, x).monic()
assert (A*A.T).eigenvals() == {s.Rational(1,2): 2, s.Integer(1): 3, s.Integer(2): 1}
assert all(p.T == p and p*p == p and p.trace() == 3 for p in P)
# The odd map is real symmetric positive semidefinite by construction.
odd = Q.charpoly(x).as_poly()
lo, hi = s.Rational(81,725), s.Rational(20,179)
assert odd.eval(0) == 0 and odd.diff().eval(0) != 0
assert odd.count_roots(0, lo) == 1
assert odd.eval(lo) * odd.eval(hi) != 0 and odd.count_roots(lo, hi) == 1
assert Q*s.eye(6).reshape(36,1) == s.zeros(36,1)
print("Exact spectra and first positive odd eigenvalue interval verified")
p3 = 64*x**3-184*x**2+160*x-43
p4 = 64*x**4-272*x**3+400*x**2-233*x+42
p5 = 64*x**5-328*x**4+620*x**3-519*x**2+176*x-14
expected_odd = x*(4*x-5)*(4*x**2-9*x+4)*p3**3*p4**2*p5**3
assert odd == s.Poly(expected_odd,x).monic()
assert s.Poly(p5,x).count_roots(lo,hi)==1
print("Odd factorization verified")
