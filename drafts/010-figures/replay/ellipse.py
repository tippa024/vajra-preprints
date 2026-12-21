"""Quarter-period readout and reconstruction of a single tone."""
import numpy as np
rng=np.random.default_rng(101)
t=2*np.pi*np.arange(64)/64
for _ in range(300):
    a,b=rng.standard_normal((2,3))
    x=np.outer(np.cos(t),a)+np.outer(np.sin(t),b)
    y=np.zeros((3,3))
    for i,j in ((0,1),(1,2),(2,0)):
        v,w=[np.mean((x[:,i]+s*x[:,j])**2) for s in [1,-1]]
        y[i,j]=y[j,i]=(v-w)/2
        y[i,i]+=(v+w)/2
        y[j,j]+=(v+w)/2
        y[3-i-j,3-i-j]-=(v+w)/2
    L=np.cross(x,np.roll(x,-16,axis=0)).mean(axis=0)
    np.testing.assert_allclose(y,np.outer(a,a)+np.outer(b,b),atol=1e-12)
    cof=np.cross(y[[1,2,0]],y[[2,0,1]])
    np.testing.assert_allclose(cof,np.outer(L,L),atol=1e-12)
    np.testing.assert_allclose(L,np.cross(a,b),atol=1e-12)
print('300 ellipse reconstructions passed')
