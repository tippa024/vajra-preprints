# Which Figures Can a Vibration Draw?

Quadratic reconstruction and isotropic shear transmission

**Vajra Institute** · Preprint 010 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### What fixes the figure?

A single tone draws at most an ellipse. How many directions transmit every shear equally? Even with arbitrary positive weights, six are necessary. At six the weights agree and the lines join opposite vertices of an icosahedron.

Contracting the isotropic fourth moment a second way forces a linear dependence between the five-dimensional shear vectors. At six axes it fixes the Gram matrix. A single quarter-period delay recovers the handedness lost by power measurements.

Six different preparations realize the axes at the same beat frequency. The two shear gains first meet at 13.28 degrees. The appendix treats the shortest geodesic and scalar spectrum of a separately prescribed quotient.

### Proofs

[Origin.lean](replay/Origin.lean) ([axioms](replay/Origin.axioms.txt))

**Lean** · Triplet Gram matrix, diagonal cost, exchange eigenvalues, alternating transitions and the split-channel identity.

**In the paper** · Sharp weighted minimum, equality geometry, harmonic projection and contraction.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B ellipse.py
python3 -B detectors.py
python3 -B origin.py
python3 -B quotient.py
```

These reconstruct 300 ellipses, compare the printed rows against Lean, test signed transitions, evaluate exact spherical moments and count quotient harmonics.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
