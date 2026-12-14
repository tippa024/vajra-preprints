# The Price of Reading an Invisible Current

A sharp work–delay law for density measurements on a fermion ring

**Vajra Institute** · Preprint 003 · v1 · 14 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Lean coverage](../../lean/README.md) · [Setup](../../VERIFY.md)

### The experiment

Fill a momentum interval or its reverse. A position camera gives identical statistics for the two preparations. Apply a phase grating, wait and take one sine-weighted count. For fixed spatial harmonic the sharp limiting price in this protocol is

$$
W\tau \ge 0.37110294344\ldots\,\hbar [\Phi^{-1}(1-p)]^2 .
$$

Here $p$ is the limiting calibrated sign error. The work is the energy left by the grating pulses. Preparation, control hardware and detection costs are excluded. Pulse times are fixed before the large-ring limit. See §2 for the exact admissible class and §5 for a single-band realization.

### Check it

From this folder run

```sh
python3 replay/one_band.py
python3 replay/bands.py
```

- [one_band.py](replay/one_band.py) enumerates 220 photographs, checks the scalar sine moments through order eight with integer arithmetic and computes finite characteristic functions by determinants.
- [bands.py](replay/bands.py) independently evolves both orbitals, including the half-site position offset. It tests the one- and three-kick protocols and reproduces the five-kick table in §6. The column called `ratio` uses the actual finite variance and squared mean. Only the limiting Gaussian law identifies this ratio with the error-normalized price.

**Next question.** Can a less restricted density measurement beat this price?

[All preprints](../../CONTENTS.md) · [History](../../HISTORY.md)
