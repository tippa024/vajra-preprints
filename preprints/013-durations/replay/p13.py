"""Reproduce the dyadic filter and four-torus tables (Python 3.10+).

python p13.py                         # standard library only
python p13.py --blocks --lattice      # optional independent NumPy checks
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import factorial
import argparse


def poly(p,x):
    return sum(a*x**i for i,a in enumerate(p))


def factor(p,r):
    w=F(1,2)-r
    return tuple((a-b*r)/w for a,b in zip((0,)+p,p+(0,)))


P=(F(1),)
for root in (F(1,4),F(1,8)):
    P=factor(P,root)
P4=factor(P,F(1,16))
P5=factor(P4,F(23,16))


def test_filters():
    for p,weight,first in [(P,7,35),(P4,15,155),(P5,7,-93)]:
        assert poly(p,F(1,2))==1 and poly(p,1)==weight and poly(p,2)==first
        assert poly(p,F(1,4))==poly(p,F(1,8))==0
        assert poly(p,F(1,16))==(F(1,8) if p==P else 0)
        print(len(p), 'durations:',*[str(x) for x in p],
              'weight',weight,'coupling',2*weight,'next',first)
    g=[F((-1)**i*factorial(i),factorial(2*i+1)) for i in range(4)]
    shear=[12*(g[j+1]+g[j]/4) for j in range(3)]
    gauge=[3*(g[j+1]+g[j]/2) for j in range(3)]
    assert shear==[1,F(-3,10),F(1,28)]
    assert gauge==[1,F(-1,5),F(3,140)]
    assert [s*poly(P,2**(j-1) if j else F(1,2)) for j,s in enumerate(shear)]==[1,F(-21,10),F(5,4)]
    assert [s*poly(P,2**j)/7 for j,s in enumerate(gauge)]==[1,-1,F(93,196)]


def responses(t,m):
    """[eps^2] Tr exp(-t D^2) with compressed D, unit torus radius."""
    k=range(-m,m+1)
    a={j:(-t*j*j).exp() for j in k}
    Z=sum(a.values())
    M=sum(a[j]*j**2 for j in k)
    N=sum(a[j]*j**4 for j in k)
    b=a[m]
    J=sum((a[j]-a[j+1])/(2*j+1) for j in range(-m,m))
    g=4*Z*t*(-2*M*Z*(Z-b/2)+(2*N*Z-2*M*M+M*Z/2)*J)
    f=4*Z*t*(-Z**2*(Z-b)/2+(M*Z+Z**2/4)*J)
    return g,f


def table():
    pi=D('3.14159265358979323846264338327950288419716939937510')
    print('u, one shear, filtered shear, filtered gauge, deficit ratio')
    for j in range(5):
        u=D('0.1')/4**j
        m=96 if j<3 else 96*2**(j-2)
        g,f=zip(*(responses(u*2**i,m) for i in range(3)))
        def filtered(x):
            return sum(z*p.numerator/p.denominator for z,p in zip(x,P))
        a=g[0]*3*u/pi**2
        b=filtered(g)*3*u/pi**2
        c=filtered(f)*3/(14*pi**2)
        print(u,*[f'{x:.9f}' for x in (a,b,c,(1-b)/(1-c))])
        if j>=2:
            assert abs(b-1+D('2.1')*u-D('1.25')*u*u)<2*u**3
            assert abs(c-1+u-D(93)/196*u*u)<2*u**3


def block_check():
    """Numerically differentiate traces from direct Fourier block spectra."""
    import numpy as np
    m=2
    t=0.2
    i=np.eye(2)
    x=np.array([[0,1],[1,0]])
    y=np.array([[0,-1j],[1j,0]])
    z=np.diag([1,-1])
    g=[np.kron(x,i),np.kron(y,i),np.kron(z,x),np.kron(z,y)]
    p=np.arange(-m,m+1)
    a=np.arange(48)*2*np.pi/48
    U=np.exp(1j*np.outer(a,p))/np.sqrt(len(a))
    def channel(h):
        return (U.conj().T*h)@U
    def tr(e,shear):
        A=np.cos(a)*e
        base=np.kron(g[0],np.diag(p))
        if shear:
            Ry,Rz=channel(np.exp(-A)),channel(np.exp(A))
        else:
            base=base+np.kron(g[1],channel(A))
            Ry=Rz=np.eye(len(p))
        s=0.
        for l in p:
            for n in p:
                B=base+l*np.kron(g[1],Ry)+n*np.kron(g[2],Rz)
                s+=np.exp(-t*np.linalg.eigvalsh(B)**2).sum()
        return s*np.exp(-t*p*p).sum()
    for shear,ref in zip((True,False),responses(D('0.2'),m)):
        H=tr(0,shear)
        def ratio(e):
            # Odd terms vanish by x -> x + pi.
            return (tr(e,shear)-H)/e**2
        estimate=(4*ratio(.005)-ratio(.01))/3
        err=abs(estimate-float(ref))
        print('block residual',err,estimate,ref)
        assert err<2e-6


def lattice(N=256):
    """Reflected midpoint sum without constructing a four-dimensional array."""
    import numpy as np
    k=2*np.pi*(np.arange(N//2)+.5)/N
    r=np.sin(k)**2
    d=1-np.cos(k)
    i,j=np.triu_indices(len(k))
    w=(2-(i==j).astype(int))/(len(k)**2)
    x=r[i]+r[j]
    y=d[i]+d[j]
    # Contributions with L >= 3 are exponentially small even at z=16.
    # All entries are retained here.
    ans=np.zeros(6)
    for low in range(0,len(x),32):
        q=slice(low,low+32)
        L=x[q,None]+x[None,:]+(y[q,None]+y[None,:])**4/144
        a=np.exp(-16*L)
        b=w[q,None]*w[None,:]
        for j in range(len(ans)):
            ans[j]+=(a*b).sum()
            a*=a
    z=16*2**np.arange(len(ans))
    B=(4*np.pi*z)**2*ans
    for j in range(len(z)-2):
        print('mesh',N,'z',z[j], 'B-1',B[j]-1,
              'residual',(B[j]-3*B[j+1]+2*B[j+2])/3)
    assert abs((B[3]-3*B[4]+2*B[5])/3-1.26e-5)<1e-7


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--blocks',action='store_true')
    parser.add_argument('--lattice',action='store_true')
    args=parser.parse_args()
    test_filters()
    with localcontext() as ctx:
        ctx.prec=42
        table()
        if args.blocks:
            block_check()
    if args.lattice:
        lattice()
