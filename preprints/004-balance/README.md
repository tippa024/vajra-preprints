# When Balance Invents the Bit

Quadratic response and tetrahedral rigidity from signed inputs

**Vajra Institute** · Preprint 004 · v1 · 14 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Lean coverage](../../lean/README.md) · [Setup](../../VERIFY.md)

### The experiment

Choose a finite reversible counter on every edge. Set its number of levels and its gains freely. Require the same output power at each single-counter preparation, and twice that power for both signed sums of distinct one-step preparations.

The first result is binary storage and a square law. To obtain the tetrahedron requires one further test. The calibrated acceptance signals must give zero return through the endpoints. Equivalently, the sum of the two response ranks equals the number of edges. Section 4 gives a sufficient test with errors.

### Check it

From this folder run

```sh
python3 replay/check.py
```

[check.py](replay/check.py) compares the full 64-word Gram matrix against a scaled identity with unit and unequal gains. It checks the edge-deleted rival, the four-cycle without a signed test, an unbounded counter, and the visibility alternatives for three through ten ports. The code checks examples. The proof of necessity is in §§2–4.

[Expected output](replay/expected.txt)

**Next question.** How much imperfection can the two response families tolerate before a different graph can pass?

[All preprints](../../CONTENTS.md) · [History](../../HISTORY.md)
