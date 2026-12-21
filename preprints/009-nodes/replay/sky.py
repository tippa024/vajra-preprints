"""Decode synthetic daily measurements. Check hourly and gradient summaries."""
from pathlib import Path
import csv
import json
import numpy as np

tables = Path(__file__).resolve().parent / 'tables'


def read(name):
    with (tables / name).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def arcseconds(x, y):
    return np.abs((x - y + 180) % 360 - 180) * 3600


def recover(p, sun):
    # Opposite channels in order 01,02,03,12,13,23 denote yz,xz,xy,xy,xz,yz.
    plus, minus = p[:, 5:2:-1], p[:, :3]
    rho = np.zeros((len(p), 3, 3))
    ind = np.arange(3)
    rho[:, ind, ind] = 1 - 2 * (plus + minus)
    rho[:, (1, 0, 0), (2, 2, 1)] = 4 * (plus - minus)
    rho[:, (2, 2, 1), (1, 0, 0)] = 4 * (plus - minus)
    assert np.allclose(p.sum(axis=-1), 1)
    w, V = np.linalg.eigh(rho)
    assert w.min() > 0
    # A scalar shift of log(rho) disappears on subtracting its minimum.
    H = ((V * np.log(w/w[:, :1])[:, None, :]) @ V.swapaxes(1, 2))/9e12
    Y = H @ (np.eye(3) - sun[:, :, None] * sun[:, None, :])
    d = Y.trace(axis1=1, axis2=2)
    assert d.min() > 0
    return Y @ H / d[:, None, None]


def ascending(early, late, rotation):
    skew = late @ early - early @ late
    pole = skew[:, (2, 0, 1), (1, 2, 0)]
    a = np.einsum('nij,nj->ni', rotation, pole)
    assert np.all(np.linalg.norm(a[:, :2], axis=1) > 0)
    return np.degrees(np.arctan2(a[:, 0], -a[:, 1])) % 360


data = read('daily.csv')
with np.load(tables / 'frames.npz') as d:
    R = d['rotation']
    axes = [d[k] for k in ('early', 'late')]
assert np.allclose(R @ R.swapaxes(1, 2), np.eye(3))
P = [np.array([[float(r[f'p_{k}_{pair}']) for pair in ('01','02','03','12','13','23')]
               for r in data]) for k in ('early','late')]
L = [recover(p, s) for p, s in zip(P, axes)]
x = ascending(*L, R)
np.testing.assert_allclose(arcseconds(x, ascending(*L[::-1], R) + 180), 0, atol=1e-6)
calculated = np.array([float(r['node_inferred_deg']) for r in data])
print('maximum deviation from stored longitudes, arcsec', arcseconds(x, calculated).max())
assert arcseconds(x, calculated).max() < 1e-4
y = np.array([float(r['node_reference_deg']) for r in data])
other = json.loads((tables / 'swiss.json').read_text())['tropical_deg']
assert len(other) == len(data) == 365
for label, ref, median in [('DE421', y, 0.282), ('second series', other, 6.666)]:
    q = np.quantile(arcseconds(x, ref), [0.5, 0.95])
    print(label, 'median and 95th percentile, arcsec', q)
    assert abs(q[0]-median) < 0.001

rng = np.random.default_rng(92322)
for count in (10**6, 10**10, 10**14):
    errors = []
    for _ in range(15):
        noisy = [recover(rng.multinomial(count, p)/count, s) for p, s in zip(P, axes)]
        errors.extend(arcseconds(ascending(*noisy, R), y))
    print(count, 'shots per reading, median and p95, arcsec', np.percentile(errors, [50,95]))

h, g = read('hourly.csv'), read('odd.csv')
err = np.median([abs(float(r['error_arcsec'])) for r in h])
assert all(v['inferred_UTC'] == r['time'] and v['reference_crossing'] == r['truth']
           for v,r in zip(h,g))
assert all(abs(float(r['gradient_per_m_s2'])) > 0 for r in g)
correct = sum(('ascending' if float(r['gradient_per_m_s2']) > 0 else 'descending')
              == r['truth'] for r in g)
print(len(h), 'crossings, median absolute error, arcsec', err)
print(len(g), 'gradient signs, correct', correct)
assert len(h) == len(g) == correct == 27 and abs(err - 2.233) < 0.001
