"""Test the tensor identities on simulated gradients in arbitrary units."""
import numpy as np
rng=np.random.default_rng(941)
def unit():
    x=rng.normal(size=3)
    return x/np.linalg.norm(x)
def tide(u):
    return 3*np.outer(u,u)-np.eye(3)
for trial in range(1000):
    s,n,R=unit(),unit(),unit()
    a,b,eta=rng.uniform(.1,2.,3)
    T=a*tide(n)+b*tide(s)
    H=(T-np.linalg.eigvalsh(T)[0]*np.eye(3))/3
    P=np.eye(3)-np.outer(s,s)
    L=H@P@H/np.trace(H@P)
    np.testing.assert_allclose(L,a*np.outer(n,n),atol=2e-11)
    c,p,t=s@n,s@R,n@R
    V=T+eta*tide(R)
    J=s@np.cross(V@s,V@V@s)
    expected=27*a*eta*(s@np.cross(n,R))*(a*c*(c*t-p)+eta*p*(c-p*t))
    np.testing.assert_allclose(J,expected,atol=1e-11)
print('1000 lunar line and determinant identities passed')
