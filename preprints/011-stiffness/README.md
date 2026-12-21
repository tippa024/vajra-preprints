# A Click Cannot Determine a Stiffness

Identification by continuous response and recoil

**Vajra Institute** · Preprint 011 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### What a complete turn hides

Two pulses can give identical measurement statistics and different energy curvatures. Two lattice excitations can match in rest energy and inertial mass and still give opposite signs for the first directional correction.

The source experiment keeps flux populations fixed and reverses a phase. The predicted arrival split is 2.03137 percentage points. Dephasing the source removes it.

For the ordered chain the quartic coefficient includes a nonnegative relaxation term. The normalized bound is strict for every length of at least three. The directional comparison uses a specified six-direction realization. The appendices also test charge assignments, additive moments and a proposed area-energy law.

### Proofs

[Matter.lean](replay/Matter.lean) ([axioms](replay/Matter.axioms.txt)) · [Spin.lean](replay/Spin.lean) ([axioms](replay/Spin.axioms.txt))

**Lean** · Integer moment inequalities, colour counts, quartic signs, finite velocity matrices and transition charges.

**In the paper** · Adiabatic response, source dynamics, the arbitrary-length chain estimate and comparison with external measurements.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B ring.py
python3 -B cube.py
python3 -B mobile.py
python3 -B charged.py
```

These exercise the source and cube models, chain expansion and charged lattice. The remaining calculations in the folder test alternative mobility and quartic calibrations.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
