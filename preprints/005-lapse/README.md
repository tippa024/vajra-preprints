# The Law That Fools Every Lapse Test

Rigidity from six changes of simultaneity

**Vajra Institute** · Preprint 005 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### What can a lapse miss?

A curvature correction passes every lapse comparison at fixed normal. Change only the third derivative of the slice and it appears in the shift. Six directions determine all 21 coefficients of the remaining Hessian. Five leave a kernel.

The comparisons hold for arbitrary metric histories in the stated jet domain. Within the local density class, the remaining terms are the Einstein bulk term, a volume term and two divergences. The squared singular values for the six restrictions lie between 1/2 and 13/4.

Born–Infeld passes the full electromagnetic flux test. The classification in §8 adds a test on increments at every background. That extra condition carries the linearity result.

### Proofs

[Clock.lean](replay/Clock.lean) ([axioms](replay/Clock.axioms.txt))

**Lean** · Axis separation and the Hessian argument, including the missing direction for five axes.

**In the paper** · The jet comparison, integration of the lapse equation, odd sector and electromagnetic classification.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B edges.py
python3 -B condition.py
```

The two symbolic calculations recover the restriction ranks, characteristic polynomials and conditioning bounds.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
