# Erasure Preserves the Constraint and Removes Shear

Two beams and a vanishing amplitude

**Vajra Institute** · Preprint 015 · v1 · 22 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

Both complete retention and complete erasure pass an energy test. Partial retention fails it. A vanishing amplitude supplies a finite directional pressure term.

### Reproduce

From this folder with the [repository requirements](../../requirements.txt) installed, run

```sh
cd replay
python p15.py
python clocks.py
```

### Formal scope

[Lean 4.24.0](replay/Claims.lean) · [Axiom report](replay/Claims.axioms.txt)

Filtered fixed point, momentum differences, beam cancellation, drift coefficient and scaled trace arithmetic.

The manuscript supplies the remaining arguments. Limiting dynamics, lapse choice, Lorentz group argument and the spatial commutator test.

[Result index](../../CONTENTS.md) · [All papers](../../README.md)
