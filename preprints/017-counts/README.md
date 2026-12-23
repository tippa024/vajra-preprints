# A Mass from Two Histograms

**Vajra Institute** · Preprint 017 · v1 · 23 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

Discard all arrival times and all ordering. The exponential rate at which two histograms agree determines the rest angle of a wave. A fixed count difference supplies a second, finite calibration.

Start with the histogram identity on p. 2 and the one-excess limit on p. 7.

## Replay

Install the [requirements](../../requirements.txt) and run from this folder with assertions enabled.

```sh
cd replay
python3 count_check.py
python3 histograms.py
python3 resolve.py
```

## Proofs

- [Counts.lean](replay/Counts.lean) · [8 declarations](replay/Counts.axioms.txt)

Lean 4.35.0 with the pinned Mathlib project checks the following results. The finite probability bounds, factorization, signed product, determinant penalty and recurrence ratio.

The paper supplies the remaining arguments. Monotonicity under convolution, Fourier asymptotics, wave construction and the mixed-derivative inverse problem.

Run `python3 lean/check_series.py` at the repository root after the [compiler setup](../../VERIFY.md). The [proof index](../../lean/README.md) distinguishes compiled results from numerical replays.
