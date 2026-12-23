# Can a Spectral Clock Bind Matter?

**Vajra Institute** · Preprint 019 · v1 · 23 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

Two models have the same free gaps and the same curvature and electric coefficients. One excludes binding. In the other a three-dimensional trial costs less than 60% of the heavy free gap.

Start with the copying theorem on p. 10 and the two allocations on pp. 13–18.

## Replay

Install the [requirements](../../requirements.txt) and run from this folder with assertions enabled.

```sh
cd replay
python3 binding.py
python3 spectrum.py
```

## Proofs

- [Binding.lean](replay/Binding.lean) · [11 declarations](replay/Binding.axioms.txt)
- [Clocks.lean](replay/Clocks.lean) · [9 declarations](replay/Clocks.axioms.txt)

Lean 4.35.0 with the pinned Mathlib project checks the following results. Exponential domination, subtraction, the spectator term, scaling identities, clipping estimates, variational inequalities, ball bound and mass shell.

The paper supplies the remaining arguments. Spectral expansion, Laplace transform, localization, existence and stress argument. Binding uses the stated neutral functional in a fixed Einstein frame.

Run `python3 lean/check_series.py` at the repository root after the [compiler setup](../../VERIFY.md). The [proof index](../../lean/README.md) distinguishes compiled results from numerical replays.
