"""Use rational histograms for the probability test, sampled matrices for dispersion."""
from fractions import Fraction as Q
from math import comb
import numpy as np
from scipy.linalg import expm
from scipy.special import ive

p = [Q(i, 7) for i in (1, 2, 4)]
q = p[::-1]
r = Q(6, 7)
for n in range(1, 33):
    prob = Q(0)
    for i in range(n+1):
        for j in range(n+1-i):
            k = n-i-j
            c = comb(n, i)*comb(n-i, j)
            left = c*p[0]**i*p[1]**j*p[2]**k
            right = c*q[0]**i*q[1]**j*q[2]**k
            assert left*right == r**(2*n)*(c*Q(1,3)**n)**2
            prob += left*right
    assert prob <= r**(2*n) <= comb(n+2,2)*prob
    assert prob > Q(12,49)**n or n == 1
print('32 rational histogram experiments passed')

pauli = [np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
left = np.array([np.kron(s, np.eye(2)) for s in pauli])
right = np.array([np.kron(np.eye(2), s.T) for s in pauli])
def combine(x,A):
    return np.einsum('k,kij->ij',x,A)
rng = np.random.default_rng(45)
err = []
for _ in range(150):
    a,b = np.sqrt(rng.dirichlet(np.ones(3),2))
    x = rng.normal(size=3)
    F = expm(-1j*combine(x,left@right))
    U = F@combine(b,right)@F@combine(a,right)
    err.append(np.linalg.norm((U+U.conj().T)/2 - np.eye(4)*((a*b)@np.cos(2*x))))
    mu = a*b/(a@b)
    assert abs(27*np.prod(mu)-np.exp(np.sum(np.log(3*mu)))) < 1.e-13
assert max(err) < 1.e-12
print('largest real band discrepancy', max(err))
m = np.array([.28,.93,1.39])
h=.001
n=np.arange(2,11)
kappa=1.27
tau=np.array([.31,.78,1.82])
def samples(j,u):
    return np.exp(-u*m**2*tau)*ive(j[:,None],kappa*tau)
def diff(u):
    return (samples(n-1,u)-samples(n+1,u)).sum(1)/(2*n)
e=max(abs(-kappa*(diff(1+h)-diff(1-h))/(2*h)-samples(n,1)@m**2))
assert e<1.e-6
print('finite circle derivative discrepancy',e)
