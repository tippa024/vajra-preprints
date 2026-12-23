"""Two tensor polarizations and a projected matter channel on one periodic coordinate."""
import numpy as np
pa = [np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
alpha = [np.kron(pa[1],s) for s in pa]
I4 = np.eye(4)
from ruler import Grid,v,rows
ax,ay,az=alpha
beta=np.kron(pa[2],np.eye(2))
m=2*np.arccos(1/3)/np.pi
k=np.array([1.,1.])
coeff=np.array([[-k[0],-k[1]],[k[1],-k[0]]])/2
def setup(N):
    x=np.arange(N)*2*np.pi/N
    s=np.array([1,0,0,1j])/np.sqrt(2)
    y=np.exp(.71*np.cos(x)+.46j*np.sin(x))[:,None]*s
    y*=np.sqrt(.02/(np.linalg.norm(y)**2*2*np.pi/N))
    return np.zeros((N,2)),np.zeros((N,2)),y
def field(y,a):return ((y@a.T)*y.conj()).sum(axis=1).real
def energy(y):
    h,p,w=y
    f=np.fft.fftfreq(len(h))*len(h)
    dh=np.fft.ifft((1j*f)[:,None]*np.fft.fft(h,axis=0),axis=0)
    dw=np.fft.ifft(f[:,None]*np.fft.fft(w,axis=0),axis=0)
    local=.5*((np.abs(dh)**2).sum(axis=1)+(p*p).sum(axis=1))
    local+=np.real((w.conj()*(dw@az.T)).sum(axis=1))+m*field(w,beta)
    b=k+h@coeff.T
    for i,a in enumerate((ax,ay)):local+=b[:,i]*field(w,a)
    return 2*np.pi*np.mean(local)
def advance(y,nsteps,direction=1,drive=True,feedback=True):
    q,p,w=(u.copy() for u in y)
    N=len(w); dt=direction*2*np.pi/N; freq=np.fft.fftfreq(N)*N
    ct=np.cos(freq*dt)[:,None]
    st=np.sin(freq*dt)[:,None]
    sw=(dt*np.sinc(dt*freq/np.pi))[:,None]
    for _ in range(nsteps):
        for sequence in [(0,1,2),(2,1,0)]:
            for a in sequence:
                op=(ax,ay,beta)[a]
                b=m
                if a<2:
                    b=k[a]+(q@coeff[a])[:,None] if feedback else k[a]
                    if drive:p-=dt/2*field(w,op)[:,None]*coeff[a]
                w=np.cos(b*dt/2)*w-1j*np.sin(b*dt/2)*(w@op.T)
            if sequence[0]==0:
                A,B=(np.fft.fft(u,axis=0) for u in [q,p])
                q=np.fft.ifft(ct*A+sw*B,axis=0).real
                p=np.fft.ifft(ct*B-(freq[:,None]*st)*A,axis=0).real
                z=w@az.T
                w=.5*(np.roll(w+z,direction,axis=0)+np.roll(w-z,-direction,axis=0))
    return q,p,w
def dist(y,r):
    return np.sqrt(sum(np.mean(abs(a-b[::len(b)//len(a)])**2) for a,b in zip(y,r)))
if __name__=='__main__':
    print('m',m)
    Nref=1536
    yref=advance(setup(Nref),Nref//4)
    print('N, rms tensor by polarization, total error, absolute energy drift, norm drift, reversal')
    prev=10
    for N in [24,48,96,192,384]:
        initial=setup(N)
        y=advance(initial,N//4)
        ret=advance(y,N//4,-1)
        q,p,w=y
        err=dist(y,yref)
        print(N,np.sqrt(np.mean(q*q,axis=0)),err,abs(energy(y)-energy(initial)),abs(np.linalg.norm(w)-np.linalg.norm(initial[2])),dist(initial,ret))
        assert err<prev/3.5 and dist(initial,ret)<1e-12
        prev=err
    frozen=advance(initial,N//4,drive=False)
    forced=advance(initial,N//4,feedback=False)
    assert np.linalg.norm(frozen[0])==0
    diff=np.linalg.norm(w-forced[2])/np.linalg.norm(w)
    print('relative change in spinor vs one-way drive',diff)
    assert diff>1e-4
    # Reconstruct a 12 x 12 x 12 snapshot and its matter impulse in link variables
    def measured(u):
        z=np.eye(3)[None,:,:].repeat(len(u),axis=0)
        z[:,0,0]+=u[:,0];z[:,1,1]-=u[:,0];z[:,0,1]=z[:,1,0]=u[:,1]
        return np.einsum('ei,zij,ej->ze',v,z,v)
    target=np.broadcast_to(measured(q[::N//12]),(12,12,12,6))
    g=Grid(12)
    r=g.lift(target)
    w0=w[::N//12]
    d=np.random.default_rng(942).normal(size=r.shape)
    obs=np.column_stack((field(w0,ax),field(w0,ay)))@coeff
    def potential(r):
        metric=rows(g.field(r))
        return (obs[:,0]*(metric[...,0,0]-metric[...,1,1])/2+obs[:,1]*metric[...,0,1]).mean()
    # Explicit directional derivatives via polarization of the quadratic map.
    dm=rows((g.field(r+d)-g.field(r-d))/2)
    analytic=(obs[:,0]*(dm[...,0,0]-dm[...,1,1])/2+obs[:,1]*dm[...,0,1]).mean()
    diff=(potential(r+1.e-4*d)-potential(r-1.e-4*d))/2.e-4
    print('ruler gradient',analytic,'discrepancy',abs(analytic-diff))
    assert abs(analytic-diff)<1e-12 and abs(analytic)>1e-8
