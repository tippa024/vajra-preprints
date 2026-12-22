"""Preprint 014. Run with python p14.py. Requires NumPy and SciPy."""
from itertools import combinations
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import brentq

SIG = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
T = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
C = np.array([1,-12,32])/3
S = .32*np.array([1,2,4])
Q = np.array([.17,.63])

def link(q):
    # Hermitian matrix followed by its two derivatives.
    m = np.zeros((3,8,8),complex)
    for i,j in combinations(range(4),2):
        a = int((i,j)==(0,1))
        b = int((i,j)==(1,2))
        h = 1j*np.exp(-q[0]*a+1j*q[1]*b)*np.einsum('i,ijk->jk',T[i]-T[j],SIG)/np.sqrt(8)
        m[:,2*i:2*i+2,2*j:2*j+2] = [h,-a*h,1j*b*h]
    return m + m.conj().transpose(0,2,1)

def realify(u):
    return np.block([[u.real,-u.imag],[u.imag,u.real]])

def reset_test():
    h,dh,dk = .7j*link(Q)
    u = expm(h)
    du = [expm_frechet(h,d,compute_expm=False) for d in (dh,dk)]
    r = realify(u)
    dr = [realify(d) for d in du]
    def lift(x,y,p,inverse):
        A = r.T if inverse else r
        deriv = [d.T if inverse else d for d in dr]
        return A@x,A@y,p-np.array([y@A.T@d@x for d in deriv])
    rng = np.random.default_rng(1)
    kick = np.zeros(2)
    worst = 0.
    for a in np.eye(16)[:8]:
        x0,y0,p0 = [rng.normal(size=n) for n in (16,16,2)]
        x,y,p = x0,y0,p0
        for s in [1,-1]:
            x = x+s*a
            x,y,p = lift(x,y,p,True)
            y = y+s*a
            x,y,p = lift(x,y,p,False)
        kick += p-p0
        worst = max(worst,np.max(np.abs([x-x0,y-y0])))
    err = max(abs(kick-np.trace(du,axis1=1,axis2=2).real))
    print('gate',kick,'reset',worst,'kick error',err)
    assert max(err,worst)<1e-12

def f(z):
    return C@np.exp(-np.outer(S,z*z))

def charges(q):
    d,*dif = link(q)
    vals=[]
    for n in [4,8]:
        l,v = np.linalg.eigh(d[:n,:n])
        fp = -2*l*((C*S)@np.exp(-np.outer(S,l*l)))
        F = [-fp@np.diag(v.conj().T@a[:n,:n]@v).real for a in dif]
        vals.append(np.array([f(l).sum(),*F]))
    return np.array([vals[0],vals[1]-vals[0],vals[1]])

def contour(q):
    # Independent quadrature for each term using physical ports 2 and 3.
    h = link(q)[0]
    w = np.arange(512)*(2*np.pi/512)
    z = 3.2*np.cos(w)+.65j*np.sin(w)
    dz = -3.2*np.sin(w)+.65j*np.cos(w)
    L = z[:,None,None]*np.eye(8)-h
    X,Y,B,A = L[:,:4,4:],L[:,4:,:4],L[:,4:,4:],L[:,:4,:4]
    G = np.linalg.inv(A)
    W = B-Y@G@X
    Wz = np.eye(4)+Y@G@G@X
    tr = lambda m: np.trace(m,axis1=1,axis2=2)
    out = np.array([tr(G),tr(np.linalg.solve(W,Wz)),tr(np.linalg.inv(L))])
    return np.mean(out*f(z)*dz/1j,axis=1).real

def force_test():
    h = 1e-5
    a = charges(Q)
    b = np.array([contour(Q)]+[(contour(Q-u)-contour(Q+u))/(2*h) for u in h*np.eye(2)]).T
    print('interior, port, full rows. Columns are trace, link force, phase force')
    print(a)
    err = np.max(abs(a-b))
    print('ratio',a[1,1]/a[2,1],'quadrature error',err)
    assert err<2e-7 and 35.9 < a[1,1]/a[2,1] < 36.
    qstar = brentq(lambda x:charges(np.array([x,Q[1]]))[2,1],0.,.17)
    print('zero of full link force',qstar,charges(np.array([qstar,Q[1]]))[:,1])

def frame_test():
    phi = (1+np.sqrt(5))/2
    n = np.array([np.roll([0.,1.,s*phi],i) for i in range(3) for s in [-1,1]])
    n /= np.linalg.norm(n,axis=1,keepdims=True)
    G = (n@n.T)**2-1/3
    assert np.allclose(G, .8*(np.eye(6)-np.ones((6,6))/6))
    for i in range(6):
        g = np.delete(np.delete(G,i,0),i,1)
        eig = np.linalg.eigvalsh(g)
        assert np.allclose(eig,[2/15]+[.8]*4)
    print('single-erasure eigenvalues',eig)

def live_test():
    from scipy.integrate import solve_ivp
    # q prescribed. Last variable integrates the force on the clamping coordinate.
    def run(c,w):
        def rhs(t,U):
            b,u,p = U
            z = np.exp(-1j*c*w*t)
            return [-1j*z*u,-1j*z.conjugate()*b,-2*c*(b.conjugate()*z*u).imag]
        y = solve_ivp(rhs,(0,np.pi/2),[1+0j,0j,0j],atol=1e-13,rtol=1e-12)
        b,u,p = y.y[:,-1]
        return [abs(u)**2,p.real]
    for w,expected in [(0,[[1,0],[1,1]]),(2*np.sqrt(3),[[1,0],[0,0]])]:
        obs = np.array([run(c,w) for c in (0,1)])
        print('sweep rate',w,'rows flat and twisted. Columns population, impulse',obs)
        assert np.max(abs(obs-expected))<1e-10

if __name__ == '__main__':
    reset_test()
    force_test()
    frame_test()
    live_test()
