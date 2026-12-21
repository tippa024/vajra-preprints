# One Record per Corner

A local connection and an explicit electrovacuum evolution

**Vajra Institute** · Preprint 007 · v1 · 21 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Calculations](replay/) · [Setup](../../VERIFY.md)

### What the corner specifies

Two paths reach the same vertex. Must they carry a vector there in the same way? Endpoint agreement and metric compatibility determine each short link. The discrepancy around a square measures curvature.

The explicit representation uses 24 prescribed coordinate entries and 24 data entries in a space of signature (24,24). A near-identity branch solves the link equations. Products around a common endpoint cancel the unknown second-order link coefficients.

The fourth-order bound concerns the grid L² error on a fixed regular interval with time step h². The inhomogeneous polarized wave computation uses a separate second-order scheme.

### Proofs

[Corner.lean](replay/Corner.lean) ([axioms](replay/Corner.axioms.txt))

**Lean** · Mixed differences, polarization and calibration identities for the corner construction.

**In the paper** · The link fixed point, first variation, reduced evolution and stability estimate.

### Reproduce the calculation

With the [dependencies](../../requirements.txt) installed, run from this folder

```sh
cd replay
python3 -B record.py
python3 -B project.py
python3 -B solve.py
python3 -B network.py
python3 -B wave.py
```

The first pair tests the Gram construction, compatibility and large-shift symmetrizer. The next two exercise the finite loop operator. The last integrates an independent continuum reference.

[All preprints](../../CONTENTS.md) · [Proof index](../../lean/README.md) · [History](../../HISTORY.md)
