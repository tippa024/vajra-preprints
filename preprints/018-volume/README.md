# The Third Reading of a Clock

**Vajra Institute** · Preprint 018 · v1 · 23 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

Two electromagnetic readings miss a wrong gravitational trace coefficient. A third measures it. Six directions recover the entire local metric response.

Start with the third pulse on pp. 3–5 and the volume identity on p. 7.

## Replay

Install the [requirements](../../requirements.txt) and run from this folder with assertions enabled.

```sh
cd replay
python3 coupled.py
python3 pulse.py
python3 ruler.py
python3 volume_check.py
```

## Proofs

- [Volume.lean](replay/Volume.lean) · [11 declarations](replay/Volume.axioms.txt)

Lean 4.35.0 with the pinned Mathlib project checks the following results. The determinant pencil, moment sign, six directions, rank implication, contraction arithmetic and electromagnetic identities.

The paper supplies the remaining arguments. Functional bracket, local Hamiltonian classification, geometry of the immersion and grid analysis. The wave run is a transverse reduction.

Run `python3 lean/check_series.py` at the repository root after the [compiler setup](../../VERIFY.md). The [proof index](../../lean/README.md) distinguishes compiled results from numerical replays.
