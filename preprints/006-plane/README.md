# Gravity and Light in a Six-Mode Plane

Canonical coordinates on a Grassmannian

**Vajra Institute** · Preprint 006 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### Where commutation fails

Six candidate metric readings commute at a symmetric plane. Move away and one bracket grows as 5t²/2 + O(t³). Taking the same readings at a momentum midpoint gives six commuting coordinates on an open set.

A three-plane in six complex modes has eighteen real coordinates. After extracting three phase–flux pairs, the midpoint prescription gives a shape map with central Jacobian determinant −√2/8. Its cotangent lift supplies the six conjugate momenta.

The construction is local and precedes constraint reduction. The homogeneous electric example specifies its Hamiltonian. A hundred forward steps and the corresponding reverse steps test the same chart away from its centre.

### Proofs

[Pivot.lean](replay/Pivot.lean) ([axioms](replay/Pivot.axioms.txt))

**Lean** · Both inverse products and the determinant of the scaled integer matrix.

**In the paper** · Symplectic reduction, the midpoint construction, local inversion and Hamiltonian interpretation.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B pivot.py
python3 -B standing.py
python3 -B inverse.py
python3 -B cosmos.py
python3 -B joined.py
```

The symbolic calculation derives the Jacobian and bracket. Numerical tests cover 32 displaced planes, 1,000 inverse trials, reversible electric evolution and a split update with transport.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
