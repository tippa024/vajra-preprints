# Finding the Lunar Nodes Underground

Ordered gravity gradients and an orbital force test

**Vajra Institute** · Preprint 009 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### What survives the background fit?

One gravity gradient puts the Moon on a line. A second, ordered in time, can orient its orbit. A separate test on 17,478 reduced laser ranges changes its answer when the background fit changes.

The synthetic calculation uses the solar axis and ordered tidal tensors. Its noiseless daily median error is 0.282 arcseconds. The force comparison uses 16,117 earlier normal points and 1,361 later points across seven quarters.

With 48 nuisance columns one retrospective choice of four coefficients improves every quarter. With 60 or 64 columns every nonzero choice worsens at least one quarter. The obstruction concerns these residuals and these four linear responses.

[Data dictionary and provenance](replay/DATA.md) · [Reduced scores](replay/scores.npz) · [Synthetic tables](replay/tables/)

### Proofs

[Tide.lean](replay/Tide.lean) ([axioms](replay/Tide.axioms.txt))

**Lean** · Polynomial expansion of the coplanarity determinant and the scalar certificate inequality.

**In the paper** · Geometric inversion, limiting argument, sensitivity and the interpretation of the reduced fits.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B geometry.py
python3 -B sky.py
python3 -B witness.py
```

The last program tests the RMS table and exact rational witnesses for the stored arrays. Training cross-products and evaluation rows are supplied. Timing reductions, orbit integrations and path reconstruction are outside this replay.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
