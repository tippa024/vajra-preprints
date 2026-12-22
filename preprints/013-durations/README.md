# What Three Return Durations Remove

Two subtractions and a spectral calibration

**Vajra Institute** · Preprint 013 · v1 · 22 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

A signed filter removes two leading powers. A fourth duration changes a coupling coefficient from 14 to 30. A fifth restores 14 while reversing a finite-scale correction.

### Reproduce

From this folder with the [repository requirements](../../requirements.txt) installed, run

```sh
cd replay
python p13.py
python p13.py --blocks --lattice
```

### Formal scope

[Lean 4.24.0](replay/Claims.lean) · [Axiom report](replay/Claims.axioms.txt)

Filter factorization, elimination and the action on selected powers.

The manuscript supplies the remaining arguments. Heat coefficients, asymptotic estimates, physical assumptions and the independent torus response.

[Result index](../../CONTENTS.md) · [All papers](../../README.md)
