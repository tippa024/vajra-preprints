"""Two allocations of one normalized trace. No physical masses are fitted."""
from math import pi, sqrt, isclose
import numpy as np
from scipy.integrate import quad

g=np.array([1., .001])
alpha=1/137
G=alpha*.0001
S=(4/pi**2)**(1/3)/sqrt(3)
def case(w1):
    w=np.array([w1, 1-w1])
    f=G/(4*alpha)*(w@g**2)
    K=3*w/(32*pi*alpha*(1-f)**3)
    a=g**2*(1-f)/f
    m0=(a/(a+g**2))**3
    m1=.5*a**3/(a+g**2)**2
    measuredG=1/(16*pi*(K@m1)/3)
    measuredAlpha=1/(32*pi*(K@m0)/3)
    assert isclose(G,measuredG,rel_tol=2.e-14)
    assert isclose(alpha,measuredAlpha,rel_tol=2.e-14)
    A=2*((K*m0)@g**4)
    B=2*((K*m0)@g**2)
    print('w, G, alpha, f, A, B',w1,measuredG,measuredAlpha,f,A,B)
    return f,A,B,a+g**2

f,A,B,b0=case(.5)
assert A>2.5 and B>2.5 and f<.01
for N in (1,2):
    C=(1+2*f)**2*(1/(A*(1-f)**3)+2/B)
    delta=1-S**2*(27*N/(8*A))**(2/3)
    ratio=N*C/(4*pi**2*delta**1.5)
    assert delta>.6 and ratio<1
    print('occupants, lower gradient factor, gain ceiling',N,delta,ratio)

f,A,B,b1=case(1.e-6)
assert A<9.e-6 and B<18.e-6 and f<.5
assert not np.allclose(b0,b1)
def density(r):
    t=max(0.,r-6.)
    chi=1-f+f*t*t
    return 4*pi*r*r*(A*chi**3*(t*t-1)**2+(B/chi if r>6 else 0))
actual=pi/6+quad(density,0,7,points=[6],epsabs=2.e-14)[0]
bound=pi/6+4*pi/3*7**3*(A+2*B)
assert actual <= bound < .6
print('one-body trial and upper bound',actual,bound)
for r in [1.,1.1,3.,20.,1.e5]:
    for f in [.00001,.1,.5,.99]:
        chi=1-f+f*r*r
        assert 8*(chi*r-1)**3 <= 27*chi**3*(r*r-1)**2 + 1.e-14
print('large-field checks passed')
