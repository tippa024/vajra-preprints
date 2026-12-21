import sympy as s
from itertools import combinations_with_replacement as pairs
def sym(q):
 x,y,z,a,b,c=q
 return s.Matrix([[x,c,b],[c,y,a],[b,a,z]])
def six(M):return s.Matrix([M[0,0],M[1,1],M[2,2],M[1,2],M[2,0],M[0,1]])
I=s.eye(3)
q=s.symbols('x y z a b c')
u=s.symbols('u:6')
K=sym(q);C=sym(u);B=K.cofactor_matrix()
D=s.trace(K*K)-s.trace(K)**2
H=s.Matrix(6,6,lambda i,j:(i+1)*(j+1)+s.KroneckerDelta(i,j))
p=s.Matrix([2,3,-1,4,1,5])
h=lambda c:(p.T*c)[0]+(c.T*H*c)[0]/2
F=h(six(C))+((p+H*six(C)).T*six(B))[0]-(six(B).T*H*six(B))[0]/6
def lapse(f):return f-sum(a*s.diff(f,a) for a in q)
assert s.expand(lapse(F)-h(six(C-B)))==0
assert s.expand(lapse(-2*s.trace(C+B))+2*s.trace(C-B))==0
assert s.expand(-2*s.trace(B)-D)==0
# The Hessian of h has 21 unknown coefficients. Test all projections.
r=s.symbols('r:21')
J=s.zeros(6)
for z,(i,j) in zip(r,pairs(range(6),2)):J[i,j]=J[j,i]=z
E=[I[:,i] for i in range(3)]
axes=[E[i]+d*E[(i+1)%3] for i in range(3) for d in (1,-1)]
rows=[];t=s.Symbol('t')
for m,v in enumerate(axes):
 X=v*v.T
 U=six((K+t*X).cofactor_matrix().diff(t).subs(t,0))
 forms=s.Poly((U.T*J*U)[0],*q).coeffs()
 rows+=forms
 print('directions and rank',m+1,s.linear_eq_to_matrix(rows,r)[0].rank())
 # Independently differentiate the solved action BEFORE restricting C=W+B.
 P=sum(val*F.diff(a) for val,a in zip(six(X),q))
 PW=P.subs(dict(zip(u,six(C+B))),simultaneous=True)
 S=sum(val*PW.diff(a) for val,a in zip(six(X),q))
 assert s.expand(S-s.Rational(2,3)*(U.T*H*U)[0])==0
assert s.linear_eq_to_matrix(rows,r)[0].rank()==21
print('lapse, shift and all 21 Hessian components verified')
# Without imposing reversal, all three components of the tangential
# response constrain the derivative of the odd coefficient.
r=s.symbols('s:36')
O=s.Matrix(6,6,r)
rows=[]
for v in axes:
 X=v*v.T
 U=six((K+t*X).cofactor_matrix().diff(t).subs(t,0))
 for value in sym(O*U)*v:
  rows+=s.Poly(value,*q).coeffs()
 M=s.linear_eq_to_matrix(rows,r)[0]
 print('odd derivative rank',M.rank())
assert M.rank()==35
assert M.nullspace()[0]==s.eye(6).reshape(36,1)

# Independent checks of the counterfeit action and its cubic shift.
r, alpha, w = s.symbols('r alpha w')
F = r + D + alpha*(r*r + 2*r*D - D*D/3)
assert s.expand(lapse(F)-(r-D)-alpha*(r-D)**2) == 0
S = K - s.trace(K)*I
for v in [a/s.sqrt(2) for a in axes]:
    X = v*v.T
    # Directional change along v in the first derivative of K. Difference
    # of grad(r-q) vanishes. Construct the full momentum before varying.
    Kt = K + 2*w*t*X
    qt = s.trace(Kt*Kt) - s.trace(Kt)**2
    rt = r + qt - D
    momentum = 2*(1+2*alpha*(rt-qt/3))*(Kt-s.trace(Kt)*I)
    diff = (v.T*momentum.diff(t).subs(t,0)*v)[0]
    assert s.expand(diff-32*alpha*w*(v.T*S*v)[0]**2/3) == 0

# Born-Infeld, in units where the field scale equals one.
d = s.Matrix(s.symbols('d:3'))
b = s.Matrix(s.symbols('b:3'))
cross = d.cross(b)
energy = s.sqrt(1+d.dot(d)+b.dot(b)+cross.dot(cross))
numerators = [s.Matrix([s.expand(energy*energy.diff(a)) for a in field])
              for field in [d,b]]
assert (numerators[0].cross(numerators[1])-energy**2*cross).applyfunc(s.expand)==s.zeros(3,1)
amp = s.Symbol('amp', real=True)
sub = dict(zip([*d,*b],[amp,0,0,0,0,0]))
Hessian = s.hessian(energy,[*d,*b]).subs(sub)
scale = s.sqrt(1+amp**2)
target = s.diag(scale**-3,scale**-1,scale**-1,scale**-1,scale,scale)
assert (Hessian-target).applyfunc(s.simplify) == s.zeros(6)
print("All six cubic differences and the Born-Infeld control verified")
