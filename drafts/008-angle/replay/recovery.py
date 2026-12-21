from fractions import Fraction as F
import math
from itertools import product
trials=0
for a in range(1,50):
 for b in range(1,50-a):
  p=[F(i,50) for i in (a,b,50-a-b)]
  x,y,z=[i-F(1,3) for i in p]
  u=sum(i*i for i in (x,y,z))
  v=x**3+y**3+z**3
  fs=[i*(1-i)**2 for i in p]
  t=sum(fs)
  assert t==F(4,9)-u+v
  assert t*t*sum((2*i/t-F(2,3))**2 for i in fs)==4*(u*u/6-u*v+u**3/4)
  trials+=1
print(trials,'exact simplex triples')
print('direction t ratio')
for d in [(1,-1,0),(2,-1,-1),(-2,1,1)]:
 for n in [100,1000,10000]:
  q=[F(1,3)+F(i,n) for i in d]
  f=[i*(1-i)**2 for i in q]
  e2=lambda p:sum((2*i-F(2,3))**2 for i in p)
  r=e2([i/sum(f) for i in f])/(e2(q)**2)
  print(d,n,math.sqrt(r))
print('limit',9/(8*math.sqrt(6)))
