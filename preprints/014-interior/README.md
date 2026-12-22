# A Force Hidden at the Boundary

Static substitution and motion of the interior

**Vajra Institute** · Preprint 014 · v1 · 22 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

A port calculation overstates a force by a factor of 35.94. Elsewhere it reverses the sign. Two devices agreeing at every fixed setting can deliver different impulses during a sweep.

### Reproduce

From this folder with the [repository requirements](../../requirements.txt) installed, run

```sh
cd replay
python p14.py
```

### Formal scope

[Lean 4.24.0](replay/Claims.lean) · [Axiom report](replay/Claims.axioms.txt)

Scalar Schur and derivative identities, displacement cancellation and the last deletion inequality with the surviving leverage as h.

The manuscript supplies the remaining arguments. Matrix proofs, dynamical counterexample, equality case and finite spectral example.

[Result index](../../CONTENTS.md) · [All papers](../../README.md)
