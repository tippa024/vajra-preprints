# One Angle in Three Apparatuses

Protection, area inversion and the cost of synchronization

**Vajra Institute** · Preprint 008 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### Which assumption selects three?

A four-port switch cancels a coupling at the same cosine that inverts the areas of a null tetrahedron. The coincidence persists for a simplex in other dimensions. A third measurement separates them.

In three spatial dimensions the shared cosine is 1/3. The switch test concerns the filtered generator. The area calculation concerns the inverse on two-forms. The joint detuning equation requires a common angle.

For a rank-one bend of a flat slice the prescribed flux density gives a cost proportional to d(d−1)(d−3). Changing the determinant exponent changes the roots. Section 5 gives the counterfamily.

### Proofs

[Areas.lean](replay/Areas.lean) ([axioms](replay/Areas.axioms.txt)) · [Recovery.lean](replay/Recovery.lean) ([axioms](replay/Recovery.axioms.txt)) · [Renewal.lean](replay/Renewal.lean) ([axioms](replay/Renewal.axioms.txt)) · [Selection.lean](replay/Selection.lean) ([axioms](replay/Selection.axioms.txt))

**Lean** · Area projectors, recovery identities, detuning, dimension factors and routing weights.

**In the paper** · Identification of a shared calibration, the observer comparison and the hypotheses relating the devices.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B ports.py
python3 -B phase.py
python3 -B selection.py
python3 -B recovery.py
```

These check complete visits, leakage and detuning, positive routing preparations and exact recovery identities.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
