from record import *
import record
J=np.eye(48)[np.r_[24:48,0:24]]/2
def star(z,f):return np.stack([f(z+a*d) for d in I])
def lift(z):return np.r_[U(z),V(z)]
def frame(z):return ((star(z,lift)-lift(z))/a).T
for a in [.1,.05,.025,.0125,.00625]:
 record.a=a
 z=np.array([.1,-.15,.05,.16])
 G=metric(z);H=star(z,metric);K=np.linalg.inv(G)
 X=frame(z);Y=star(z,frame)
 Q0=K@X.T@J@Y
 T=np.zeros_like(H)
 for _ in range(24):
  R=H-G-T.swapaxes(1,2)@G@T
  T=.5*K@(R.swapaxes(1,2)+R.transpose(1,2,0)-R.transpose(2,0,1))
 Q=I+T
 print(a,abs((Q0-I)-(Q0-I).transpose(2,1,0)).max(),
       abs(Q0.swapaxes(1,2)@G@Q0-H).max(),abs(Q-Q0).max(),
       abs(Q.swapaxes(1,2)@G@Q-H).max())
 assert abs(Q.swapaxes(1,2)@G@Q-H).max() < 1e-12

# Normal-derivative reduction in Section 8. Unit lapse, shift of length 2.
beta = np.array([2., 0., 0.])
B = np.diag([1., 2., 3.]) - np.outer(beta, beta)
assert np.linalg.eigvalsh(B).min() < 0.
P = B + np.outer(beta, beta)
sym = np.eye(4)
sym[1:,1:] = P
assert np.linalg.eigvalsh(sym).min() > 0.
for n in np.vstack([np.eye(3), [1., -2., 3.]]):
 speed = beta @ n
 width = np.sqrt(n @ P @ n)
 symbol = speed * np.eye(4)
 symbol[0,1:] = n @ P
 symbol[1:,0] = n
 np.testing.assert_allclose(sym @ symbol, symbol.T @ sym)
 np.testing.assert_allclose(np.sort(np.linalg.eigvals(symbol)),
                            [speed-width, speed, speed, speed+width], atol=1e-13)
print("shifted principal symbol and symmetrizer verified")
