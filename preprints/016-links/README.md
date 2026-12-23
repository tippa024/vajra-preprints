# Which Link Motions Survive Reordering?

**Vajra Institute** · Preprint 016 · v1 · 23 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [BibTeX](cite.bib) · [Setup](../../VERIFY.md)

Two operations on six binary links disagree on most inputs. Exactly eight dimensions in odd parity survive every ordering. A positive six-path filter selects them.

Start with the 24 by 24 minor on p. 3 and the six paths on p. 4.

## Replay

Install the [requirements](../../requirements.txt) and run from this folder with assertions enabled.

```sh
cd replay
python3 exact.py
python3 links.py
python3 wave.py
```

## Proofs

- [Links.lean](replay/Links.lean) · [9 declarations](replay/Links.axioms.txt)

Lean 4.24.0 with Std checks the following results. All eight eigenvectors, their Gram and deficit matrices, an inverse minor of the commutator, the filter factor and the range criterion.

The paper supplies the remaining arguments. Pulse synthesis, spinor classification and unitary completion. The speed statement assumes the indicated isometric reading.

Run `python3 verify.py lean` at the repository root after the [compiler setup](../../VERIFY.md). The [proof index](../../lean/README.md) distinguishes compiled results from numerical replays.
