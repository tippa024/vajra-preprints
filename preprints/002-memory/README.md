# Fast Transitions Force Slow Memory

A local spectral test for energy fluctuations in Gibbs states

**Vajra Institute** · Preprint 002 · v1 · 14 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Lean coverage](../../lean/README.md) · [Setup](../../VERIFY.md)

### The experiment

Exclude every frequency near zero. Measure absorption in one fixed positive band at every site. If this weight stays uniformly positive in finite-range Gibbs systems, a broad normalized energy profile retains at least half its thermal correlation for a time bounded below by a constant times its width. Width means the inverse discrete gradient norm in §2. In a translation invariant medium a single representative probe suffices.

### Check it

From this folder run

```sh
python3 replay/disorder.py
python3 replay/matchings.py
```

- [disorder.py](replay/disorder.py) computes the witness and tests 80 profiles on each of four nonuniform spin rings. The finite bounds use separate constants for each ring. The analytic proof supplies the volume-independent result.
- [matchings.py](replay/matchings.py) enumerates 417 perfect matchings on a periodic two-by-two-by-two array with four vertices per cell. The first three edges form a star inside each cell. The other three connect its outer vertices across the three coordinate shifts. The Hamiltonian flips alternating occupations along 48 projected length-ten cycles selected on the infinite cover. Short winding cycles are excluded. The calculation checks the thermal overlap, second moment, band weight, free-energy curvature and a separate three-temperature test of uniform flatness.

The measure includes zero-frequency weight. A strictly static constrained example in §4 illustrates why the result alone does not imply transport.

**Next question.** Which second local measurement would force some of the retained weight to move?

[All preprints](../../CONTENTS.md) · [History](../../HISTORY.md)
