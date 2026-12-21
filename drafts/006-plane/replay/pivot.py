# Exact derivative of the standing reading. Coordinates 12,13,21,23,31,32.
import sympy as s
I=s.eye;Z=s.zeros;i=s.I;r=s.Rational
L=s.Matrix([[1,1,0,1,0,1],[0,1,1,-1,1,0],[1,0,1,0,-1,-1],
 [-i,i,0,i,0,-i],[0,-i,i,i,i,0],[i,0,-i,0,i,-i]])/2
u=L.H*I(3).col_join(I(3))/s.sqrt(2)
W=s.Matrix([[1,0,-1],[-1,1,0],[0,1,-1]])/2
P=I(3)/2+s.ones(3)/6
assert P*P==I(3)-W.T*W
V=P.col_join(W)
b=2*V*V.H-I(6)
assert b==L.H*s.diag(1,1,1,-1,-1,-1)*L
l=I(3)[[1,2,0],:];wt=l.col_join(l+I(3))
F=[]
for a in range(3):
 for j in range(3):
  if a==j:continue
  dw=i*I(3)[:,a]*I(3)[j,:]/2
  x=s.Matrix(3,3,s.symbols('x:9'))
  g=s.solve(list(P*x+x*P+dw.H*W+W.H*dw),list(x),dict=True)[0]
  t=x.subs(g).col_join(dw)
  m=2*(t*V.H+V*t.H)
  da=s.Matrix([-s.im(m[k+3,k]/b[k+3,k]) for k in range(3)])
  d=s.diag(*(wt*da))
  R=s.re(u.H*(m+i*(d*b-b*d))*u)
  F.append(s.Matrix([R[t,t] for t in range(3)]+[s.sqrt(2)*R[t,j]
   for t,j in [(0,1),(0,2),(1,2)]]))
T=s.Matrix.hstack(*F)
print('determinant',T.det())
assert s.simplify(T.det()+s.sqrt(2)/8)==0
