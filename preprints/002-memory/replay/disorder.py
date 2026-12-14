"""Finite disordered rings. Direct spectral test of the profile argument."""
import numpy as np

def run(n):
    # Real local terms. The energy matrix is noncommuting with each probe.
    beta, a = .7, .5
    states = np.arange(1 << n)
    x = np.arange(n)
    z = 1. - 2.*((states[None, :] >> x[:, None]) & 1)
    flip = np.eye(len(states))[states[None, :] ^ (1 << x[:, None])]
    sites = np.array([np.diag((.55+.12*np.cos(2.1*j))*z[j]
                         + (.15+.03*np.sin(j))*z[j]*z[(j+1) % n])
                      + (.24+.06*np.cos(j))*flip[j] for j in x])
    E, U = np.linalg.eigh(sites.sum(0))
    p = np.exp(-beta*(E-E.min()))
    p /= p.sum()
    omega = E[:, None] - E[None, :]
    r = abs(omega)*beta
    weight = np.maximum(p[:, None],p[None, :])
    weight[r>0] *= -np.expm1(-r[r>0])/r[r>0]
    h = U.T @ sites @ U
    b = U.T @ flip @ U
    G = np.exp(-a*omega**2)
    Y = (b*G*np.exp(beta*omega))@b - b@(b*G)
    X = (Y+Y.transpose(0,2,1))/2
    response = b*b*p[None,None,:]
    band = response[:,(omega>=.4)&(omega<=2.2)].sum(axis=1)
    m = (response*np.maximum(omega,0)*G*(-np.expm1(-r))).sum(axis=(1,2))
    assert band.min()>.01
    assert m.min()>=band.min()*.4*np.exp(-a*2.2**2)*(1-np.exp(-beta*.4))
    assert np.max(abs(np.diagonal(X,axis1=1,axis2=2)@p))<1e-10
    h -= (np.diagonal(h,axis1=1,axis2=2)@p)[:,None,None]*np.eye(len(p))
    def gram(A,B,weights):
        return (A*weights).reshape(n,-1)@B.reshape(n,-1).T
    H,M,C = (gram(A,B,weight) for A,B in ((h,h),(X,h),(X,X)))
    L = gram(h,h,weight*omega**2)
    assert np.max(abs(L.sum(1)))<2e-12
    assert np.max(abs(M.sum(1)-m))<2e-12
    # Use the actual absolute row and displacement bounds on this finite ring.
    C0 = np.max(abs(C).sum(1))
    C1 = sum(min(j,n-j)*np.max(abs(M[x,(x+j)%n])) for j in x)
    C2 = sum(min(j,n-j)**2*np.max(abs(L[x,(x+j)%n])) for j in x)/2
    floor = m.min()**2/(4*C0)
    assert min(C1,C2,floor)>0
    rng = np.random.default_rng(710+n)
    count=0
    for k in range(80):
        f = (1 if k%2==0 else 0) + (.01 if k%2==0 else 1.)*rng.normal(size=n)
        f = f/np.linalg.norm(f)
        eta = np.linalg.norm(np.roll(f,1)-f)
        assert abs(f@M@f - (f*f)@m) <= C1*eta+1e-12
        assert f@L@f <= C2*eta**2+1e-12
        if 2*C1*eta>m.min():
            continue
        count+=1
        h_f = np.einsum('i,ijk->jk',f,h)
        measure = h_f**2*weight
        chi = f@H@f
        assert chi>=floor and abs(chi-measure.sum())<1e-12
        low = measure[np.abs(omega)<=eta*np.sqrt(2*C2/floor)].sum()
        assert low >= chi/2-1e-12
        time = np.sqrt(floor/C2)/eta
        assert np.sum(measure*np.cos(omega*time)) >= chi/2-1e-12
    assert count>=35
    print(f'{n} sites, band minimum {band.min():.6f}, finite floor {floor:.6f}, eligible profiles {count}/80')

if __name__=='__main__':
    for n in (5,6,7,8):
        run(n)
    print("PASS")
