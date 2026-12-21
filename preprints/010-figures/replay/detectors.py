"""Check the printed integer certificate, then drive and read the 64-state device."""
import itertools
from pathlib import Path
import re
import numpy as np

here = Path(__file__).resolve().parent
tex = (here.parent / "paper.tex").read_text(encoding="utf-8")
lean = (here / "Origin.lean").read_text(encoding="utf-8")
source = {int(k): list(map(int, re.findall(r"-?\d+", v)))
          for k, v in re.findall(r"\| (\d+) => row (.+?) j", lean)}
row = r"\\\(\\mathtt\{([+0-]{3})\}\\\)"
table = re.findall(r"(\d+)&" + row + "&" + row, tex)
words = {int(k): [{"0": 0, "-": -1, "+": 1}[c] for c in a+b] for k, a, b in table}
assert len(table) == len(words) == 18 and words == source
U = np.zeros((64,6))
for k, vals in words.items():
    U[k] = vals
U /= np.sqrt(8)
edges = list(itertools.combinations(range(4), 2))
occupancy = (np.arange(64)[:, None] >> np.arange(6)) % 2
incidence = np.array([[i in e for i in range(4)] for e in edges], dtype=int)
N = occupancy @ incidence
t = np.array([[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]])
for chi in [0., .5*np.arcsin(1/np.sqrt(5)), .4, -.2, 1.]:
    directions = []
    for i,j in edges:
        a, d = (t[i]+t[j])/2, (t[i]-t[j])/np.sqrt(8)
        b = (np.cross(a,d)+1j*d)/np.sqrt(2)
        lo, hi = U[:,:3] @ a, U[:,3:] @ b
        state = (lo+np.exp(-1j*chi)*hi)/np.sqrt(2)
        y = 8*np.sqrt(2)*(abs(state)**2-(abs(lo)**2+abs(hi)**2)/2) @ N
        v = d*np.cos(chi)-np.cross(a,d)*np.sin(chi)
        np.testing.assert_allclose(y, t @ v, atol=2e-14)
        directions.append(v)
    V = np.array(directions)
    u = np.sin(2*chi)**2
    predicted = sorted([0]+[1-u]*3+[(1+3*u)/2]*2)
    np.testing.assert_allclose(np.linalg.eigvalsh((V@V.T)**2-1/3), predicted, atol=1e-14)
print("18 printed rows, 30 preparations and five shear spectra verified")
