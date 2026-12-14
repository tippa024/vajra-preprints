"""Two-band read with split phase gates. NumPy, SciPy, Python 3.
Run OPENBLAS_NUM_THREADS=1 python split.py. No data files, no fitted parameters.
All deadlines are measured from the beginning of the first gate.
"""
from math import pi,cos,sin,sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

a=pi/4
def radius(s):
    return np.hypot(1,1-np.cos(s))
def f(s):
    return -np.cos(s)-radius(s)
def speed(s):
    return sin(s)*(1-(1-cos(s))/radius(s))
def fpp(s):
    return cos(s)*(1-(1-cos(s))/radius(s))-sin(s)**2/radius(s)**3
def metric(s):
    # <u_l|h''|u_l> - f'' in the frame using j,j+1/2 as position.
    nx=f(s)**2/(f(s)**2+abs(1-np.exp(1j*s))**2)
    e1=-2*cos(s)*nx
    return -(3*e1+f(s))/4-fpp(s)
b=brentq(lambda b:speed(a+b)-2*speed(a-b),.6,.601,xtol=1e-15)
R=radius(a+b)
spacing=pi/(1+R)
gamma=(R-1)*spacing
c=cos(gamma)
I0=(speed(a+b)+speed(a-b))/(2*pi)

def optimal(D,c=c):
    assert D>0 and isinstance(D,int)
    w=np.ones(1)
    for j in range(D):
        x=((1-c)*cos((2*j+1)*pi/(2*D))-1-c)/2
        w=np.convolve(w,np.array([1,-2*x,1])/(2-2*x))
    assert abs(w.sum()-1)<1e-13 and min(w)>0
    return w
def gain(d,w,omega):
    return abs(np.polynomial.polynomial.polyval(np.exp(1j*omega*d),w))**2
def predicted(d,w,b=b,I0=I0,harmonic=3):
    def term(s):
        return metric(s)*gain(d,w,2*radius(s))
    return harmonic**2*pi**2*(I0+quad(term,b-a,b+a,epsabs=1e-14,epsrel=1e-12)[0]/(2*pi))

def band(s):
    # Alternative real-space orbital frame (X,Y) at (j,j+1/2)
    h=np.zeros((len(s),2,2),complex)
    h[:,0,0]=-2*np.cos(s)
    h[:,0,1]=1-np.exp(-1j*s)
    h[:,1,0]=1-np.exp(1j*s)
    e,U=np.linalg.eigh(h)
    assert abs(e[:,0]-f(s)).max()<1e-13
    return e,U
def run(n,d,w,alpha=4.,sign=1,center=b,z=3*pi/2,harmonic=3):
    P=3*n+1
    assert n%2==0
    N=4*P
    dk=2*pi/N
    q=harmonic*dk
    e,U=band(np.arange(N)*dk)
    Ut=U.conj().transpose(0,2,1)
    def free(dt):
        return (U*np.exp(-1j*e*dt)[:,None,:])@Ut
    r=int(round(center/dk))*sign
    I=np.arange(-(P//2),P//2+1)
    J=(I+r)%N
    E=lambda k: f(dk*(I+k)).sum()
    tau=(2*z/harmonic)/(E(r+1)+E(r-1)-2*E(r))
    assert tau>d*(len(w)-1)
    V=U[J,:,0]
    W=np.zeros((N,2,P),complex)
    W[J,:,np.arange(P)]=V
    x=(np.arange(N)[:,None]+np.array([0.,.5]))*q
    C=np.cos(x)[:,:,None]
    S=np.sin(x).reshape(2*N,1)
    to_pos=lambda W:np.fft.ifft(W,axis=0,norm='ortho')
    to_k=lambda W:np.fft.fft(W,axis=0,norm='ortho')
    energy=lambda W:np.sum(e[:,:,None]*abs(Ut@W)**2)
    E0=energy(W)
    for j,u in enumerate(w):
        if j:
            W=free(d)@W
        W=to_k(np.exp(-1j*alpha*u*C)*to_pos(W))
    cost=energy(W)-E0
    W=to_pos(free(tau-(len(w)-1)*d)@W).reshape(2*N,P)
    SW=S*W
    M=W.conj().T@SW
    mu=np.trace(M).real
    variance=np.linalg.norm(SW)**2-np.linalg.norm(M)**2
    return N,mu,variance,cost,N*cost/alpha**2

if __name__ == '__main__':
    # Positive and negative stationary fillings. At this deadline cos A - cos B = 2.
    alpha=2.
    for ell in (1,2,3,5):
        for tag,dt,w in [('single',1.,np.ones(1)),('three',spacing,optimal(1))]:
            target=predicted(dt,w,harmonic=ell)
            for n in (32,128):
                N,mu,var,cost,nw=run(n,dt,w,alpha,harmonic=ell)
                if n==32:
                    rev=run(n,dt,w,alpha,sign=-1,harmonic=ell)
                    assert abs(rev[1]+mu)<1e-8 and abs(rev[2]-var)<1e-8 and abs(rev[-1]-nw)<1e-6
                print(f'{ell=} {tag:6} {N=} mean={mu:.6f} var={var:.6f} work_scaled={nw:.7f} limit={target:.7f}')
            assert abs(nw/target-1)<.025 and abs(mu/(ell*alpha)-1)<.05 and abs(var/(ell/2)-1)<.08
    z=brentq(lambda z:4*z*cos(z)-sin(z),1.,pi/2)
    cstar=z/(4*sin(z)**4)
    vstar=speed(2*a)
    dstar=pi/(1+sqrt(2))
    wstar=optimal(2,cos(dstar*(sqrt(2)-1)))
    print(f'z* = {z:.12f}, infimum = {cstar:.12f}')
    assert abs(cstar-.37110294344)<1e-10
    for ell in (1,2,3,5):
        nwstar=predicted(dstar,wstar,b=a,I0=vstar/(2*pi),harmonic=ell)
        muStar=-ell*alpha*sin(z)**2
        tauStar=z/(ell*pi*vstar)
        lim=nwstar*alpha**2*tauStar*(ell/2)/muStar**2
        assert cstar-1e-10 < lim < cstar+1e-5
        print('efficient', ell, 'five-pulse limit', '%.10f'%lim)
        for n in (64,128,256):
            N,mu,var,cost,nw=run(n,dstar,wstar,alpha,center=a,z=z,harmonic=ell)
            # Reconstruct the actual delay from the grid.
            grid=np.arange(-((N//4)//2),(N//4)//2+1)
            step=2*pi/N
            E=lambda k:f(step*(grid+k)).sum()
            k=int(round(a/step))
            tau=(2*z/ell)/(E(k+1)+E(k-1)-2*E(k))
            ratio=cost*tau*var/(mu*mu)
            print(f'{N=} mean={mu:.6f} var={var:.6f} work_scaled={nw:.7f} ratio={ratio:.7f}')
        assert abs(mu/muStar-1)<.02 and abs(nw/nwstar-1)<.01 and abs(ratio/lim-1)<.02
    print("PASS")
