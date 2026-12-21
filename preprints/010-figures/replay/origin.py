"""Normalized sixth-degree angular coefficients and fixed rays."""
from math import sqrt
import sympy as s

x,y,z=s.symbols('x y z')
p=-s.sqrt(104)/3*sum(s.legendre(6,a) for a in (x,y,z))
q=-s.sqrt(s.Rational(15015,32))*(x*x-y*y)*(y*y-z*z)*(z*z-x*x)
def avg(h):
 return s.simplify(sum(b*s.prod(s.factorial2(i-1) for i in powers)
   /s.factorial2(sum(powers)+1) for powers,b in s.Poly(h,x,y,z).terms()
   if all(i%2==0 for i in powers)))
b=40*s.sqrt(26)/323
assert [avg(a) for a in (p*p,q*q,p*q,p**3,p*p*q,p*q*q,q**3)]==[
 1,1,0,b/11,0,b,0]
for sign in [-1,1]:
 v=sign/s.sqrt(5)
 pos={x:0,y:s.sqrt((1+v)/2),z:s.sqrt((1-v)/2)}
 assert s.simplify((q/p).subs(pos))==sign*s.sqrt(s.Rational(21,11))
 r=.07*sign
 for _ in range(500):r=22*r/(1+11*r*r)
 assert abs(r-sign*sqrt(21/11))<1e-13
print('Angular moments and signed fixed ratios pass')

# The six directed representatives, one per unoriented axis.
u=s.symbols('u',real=True)
A,B=s.symbols('A B',real=True)
V=[s.Matrix(v) for v in [(0,A,B),(0,A,-B),(B,0,A),(-B,0,A),(A,B,0),(A,-B,0)]]
def dot4(x,y):
 return s.factor(s.Poly((x.dot(y))**2,A,B).as_expr().expand().subs(
    {A**4:(1+u)**2/4,B**4:(1-u)**2/4,A**2:(1+u)/2,B**2:(1-u)/2}))
G=s.Matrix(6,6,lambda i,j:dot4(V[i],V[j])-s.Rational(1,3))
l=s.symbols('l')
assert s.simplify(G.charpoly(l).as_expr()-l*(l-1+u**2)**3*(l-(1+3*u**2)/2)**2)==0
assert s.simplify(G.subs(u,1/s.sqrt(5)))==s.Rational(4,5)*(s.eye(6)-s.ones(6)/6)
print('Exact shear spectrum and equal-gain projector pass')
