"""Complete visits, the spectral reference, and the shared detuning curve."""
from itertools import permutations, combinations

import numpy as np


I = np.eye
sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
signs = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
n = signs / np.sqrt(3)
gamma = n @ sigma.reshape(3, 4)
gamma = gamma.reshape(4, 2, 2)
edges = list(combinations(range(4), 2))


def check(x, target):
    np.testing.assert_allclose(x, target, atol=2e-13, rtol=2e-13)


def route(h):
    a, b, c = h
    return 1j * np.array([[0, a, b, c], [-a, 0, c, -b],
                          [-b, -c, 0, a], [-c, b, -a, 0]])


def complete(h, blocks):
    c = route(h)
    u = c[:, :, None, None] * blocks[None, :, :, :]
    v = np.zeros_like(u)
    for i, j, k, l in permutations(range(4)):
        v[l, i] += u[l, k] @ u[k, j] @ u[j, i]
    return [a.transpose(0, 2, 1, 3).reshape(4 * blocks.shape[1], -1) for a in (u, v)]


def exterior(g):
    return np.array([[g[i, k] * g[j, l] - g[i, l] * g[j, k]
                      for k, l in edges] for i, j in edges])


rng = np.random.default_rng(981)
for a in rng.normal(size=(100, 3)):
    h = a / np.linalg.norm(a)
    scalar, visit = complete(h, np.ones((4, 1, 1)))
    check(visit, -route(h * (1 - h*h)))
    check(scalar @ scalar, I(4))

h = np.ones(3) / np.sqrt(3)
U, visit = complete(h, gamma)
check(visit, 2*U/9)
check(U.conj().T @ U, I(8))
V0 = np.vstack([I(2), 1j*np.vstack(sigma)]) / 2
M = V0 @ V0.conj().T
Q = I(8) - M
check((U + U.conj().T)/2, Q/3 - M)
check(U @ V0, -V0)
J = (U - U.conj().T) * 3/(2j*np.sqrt(8))
check(J @ J, Q)
check(np.trace(J), 0)
V = signs/2
L = np.vstack([I(2), *sigma]).reshape(4, 2, 2).astype(complex)
L[1:] *= 1j
L = np.einsum('ij,iab->iajb', I(4), L).reshape(8, 8)
L = L @ np.kron(route(h).conj().T, I(2)) @ U @ np.kron(np.c_[np.ones(4)/2, V], I(2))
check(L.conj().T @ L, I(8))
check(L @ np.vstack([np.zeros((2, 2)), np.vstack(sigma)]) / np.sqrt(3), V0)
print("Complete visits and spectral projector passed")

# Compare a stored bilinear curvature tensor on two unit-time null frames.
eta = np.diag([-1., 1., 1., 1.])
K = np.vstack([np.ones(4), n.T])
G = K.T @ eta @ K
A = exterior(G)
Ps = exterior(V @ V.T)
Pm = I(6) - Ps
check((9/16)*(Ps-Pm/3) @ A, I(6))
B = I(4)
B[0, 0] = 3/np.sqrt(8)
B[1:, 0] = B[0, 1:] = -n[0]/np.sqrt(8)
B[1:, 1:] += (B[0, 0]-1)*np.outer(n[0], n[0])
check(B.T @ eta @ B, eta)
# Kulkarni-Nomizu product of eta and one fixed random symmetric matrix.
S = rng.normal(size=(4, 4))
S += S.T
R = (np.einsum('ik,jl->ijkl', eta, S) + np.einsum('ik,jl->ijkl', S, eta)
     - np.einsum('il,jk->ijkl', eta, S) - np.einsum('il,jk->ijkl', S, eta))
Ric = np.einsum('ik,ijkl->jl', eta, R)
R6 = np.array([[R[i, j, k, l] for k, l in edges] for i, j in edges])
L0, L1 = [exterior(F).T @ R6 @ exterior(F) for F in (K, B @ K)]
den = Ric[0, 0] - B[:, 0] @ Ric @ B[:, 0]
assert abs(den) > 1e-6

Z = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))
Z += Z.conj().T
for c in np.r_[1/3, np.linspace(.05, .95, 37)]:
    W = -M + c*Q + 1j*np.sqrt(1-c*c)*J
    F = Z/4 + 3*(W.conj().T @ Z @ W + W @ Z @ W.conj().T)/8
    leak = (1-3*c)/4
    check(M @ F @ Q, leak*M @ Z @ Q)
    check(M @ F @ M, M @ Z @ M)
    cal = (9/16)*(Ps-c*Pm)
    check(cal @ A, I(6)-4*leak*Pm)
    D = 2*np.trace(cal @ (L0-L1))/den
    check(D, 8*leak)
    check((1-D/2)**2/(3*c*c), 3.)
print("Observer and coupling tests passed at 38 settings")
