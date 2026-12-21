import numpy as np
from rectify import W0, I, e, w, sq, adj, j, weights, L, err, state, chart
def rebuild(y):
 A,E=y[:3],y[3:6]
 Y=W0.copy()
 Y[~I(3,dtype=bool)]+=(y[6:12]+1j*y[12:])/2
 Y[e,e]=0
 r=.5-np.einsum('ijk,ij->k',w,abs(Y)**2)
 Y[e,e]=np.sign(W0.diagonal())*np.sqrt(r)
 V=np.vstack([sq(I(3)-adj(Y)@Y,.5),Y])
 B=2*V@adj(V)-I(6)
 a=-np.angle(B[e+3,e]/j[e+3,e])
 g=np.exp(-1j*(weights@(A-a)))
 B=g[:,None]*B*g.conj()
 c=B[e+3,e]
 z=(B[e+3,e+3]-B[e,e]).real/2;r=np.hypot(z,abs(c))
 d=(np.arccos((z+E)/r)-np.arccos(z/r))/2
 U=I(6,dtype=complex)
 U[e,e]=U[e+3,e+3]=np.cos(d)
 U[e+3,e]=-np.sin(d)*c/abs(c)
 U[e,e+3]=-U[e+3,e].conj()
 return U@B@adj(U)

if __name__ == "__main__":
    rng=np.random.default_rng(4482)
    out=[]
    for x in .08*rng.normal(size=(1000,18)):
     T=rebuild(chart(x))
     out.append((err(T-state(x)),err(T@T-I(6))))
    print('inverse, retention',np.max(out,axis=0))
    assert np.max(out) < 5.e-12
