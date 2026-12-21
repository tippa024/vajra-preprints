"""Pair calibration by a local coupling to the continuum of broken ties.
Units a = hbar = m0 = 1, c^2 = 3. Python 3, NumPy and SciPy.
"""
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
B=.75
M=2-B/3
g=2/(B+np.sqrt(B**2+4*B))
bare=-1/(96*M)
target=-1/(24*M**3)
lam=np.sqrt(2*(bare-target)/g)
assert lam**2<27*B/(128*M)
print('B, M, g, lambda:', B,M,g,lam)
print('lambda^2 and sufficient stability threshold',lam**2,27*B/(128*M))
print('uncorrected quartic and desired quartic',bare,target)
def lowest(Q,N=120):
    # Basis r = 3, 2, 4, 5, ..., N+3. Rephase so all entries are real.
    diag=np.r_[np.full(2,4/M),B+1,np.full(N-1,B+2)]
    off=np.r_[-4*np.cos(Q/2)/M,4*lam*np.sin(Q/2)**2,np.full(N-1,-np.cos(Q/2))]
    return eigvalsh_tridiagonal(diag,off,select='i',select_range=(0,0))[0]
for Q in np.linspace(0,np.pi,101):
    assert lowest(Q)>-1e-12
print('Q, lowest energy above rest, extracted quartic, error')
def coef(Q):
    return (lowest(Q)-Q**2/(2*M))/Q**4
for Q in (.2,.1,.05,.025,.0125):
    print(Q,lowest(Q),coef(Q),coef(Q)-target)
extrap=(4*coef(.025)-coef(.05))/3
print('Richardson estimate',extrap,'absolute error',abs(extrap-target))
assert abs(extrap-target)<1e-8
