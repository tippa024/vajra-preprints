"""Normalized angular coefficients and recursive challenge transfer."""
from math import pi,tan,sin,cos,sqrt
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

m=2
l,h=4*m,4*m+.5
for _ in range(60):
 d=.5*(l+h)
 if tan(pi*d)/d<tan(m*pi/d):l=d
 else:h=d
v=sin(m*pi/d); D=v*cos(m*pi/d)*sqrt(1-d**-2)*abs(sin(pi*d))
t=D/(1+D)
for _ in range(5000):t=v*(3*t-t**3)/2
assert abs(t-sqrt(3-2/v))<1e-13
assert round(D*t,8)==.10154581
print("m, d, s, D, final gap", m,d,v,D,D*t)
