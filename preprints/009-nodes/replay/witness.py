"""Exact deterministic tests for the reduced binary64 inputs."""
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp


def rational(x):
    return Fraction(float(x))


def gradient(block):
    return [sum(rational(u)*rational(v) for u,v in zip(block[:,0],block[:,k]))
            for k in range(1,5)]


def gain(block, h):
    # Decrease in the unweighted sum of squared one-way residuals, mm^2.
    projected = [sum(rational(x)*y for x,y in zip(row[1:],h)) for row in block]
    return sum(t*(2*rational(e)-t) for t,e in zip(projected,block[:,0]))


def rms(v):
    return np.sqrt(np.mean(v*v))


data = np.load(Path(__file__).with_name('scores.npz'))
quarter = data['time'].astype('datetime64[M]').astype(int)//3 - 220
np.testing.assert_array_equal(np.bincount(quarter), [384,151,200,287,197,116,26])
for key, expected in [('B+', (24.106,24.011)), ('rich', (23.269,23.301)),
                      ('wider', (22.291,22.304))]:
    a,b = data[key+'stat']
    assert b > 0
    z = data[key]
    assert z.shape == (1361,5) and np.isfinite(z).all()
    y,x = z[:,:2].T
    values = rms(y), rms(y-x*(a/b))
    np.testing.assert_allclose(values, expected, atol=0.0005, rtol=0)
    print(key, 'training coefficient, held baseline and corrected RMS', a/b, *values)
    blocks = [z[quarter == j] for j in range(7)]
    if key == 'B+':
        h = tuple(Fraction(t,1000) for t in (6310,257,-7930,9716))
        gains = [gain(block,h) for block in blocks]
        assert min(gains) > 0
        print('held-data control, seven SSE decreases in mm^2', list(map(float,gains)))
        continue
    G = sp.Matrix([gradient(blocks[j]) for j in (0,1,3,4,5)])
    M = G.T.col_join(sp.ones(1,5))
    A = M.inv()
    w = A[:,4]
    assert all(p>0 for p in w) and sum(w)==1 and G.T*w==sp.zeros(4,1)
    print('quarter weights', list(map(float,w)))
    r2 = min(w[j]**2 / sum(t**2 for t in A[j,:4]) for j in range(5))
    floor = sp.Rational(7307 if key=='rich' else 4228,10000)
    assert floor**2 < r2 < (floor+sp.Rational(1,10000))**2
    print('simplex inradius in mm^2', float(sp.sqrt(r2)))
