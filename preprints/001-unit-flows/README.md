# Conservation Makes Strangers Interfere

Unit flows and a sharp covariance bound for uniform spanning trees

**Vajra Institute** · Preprint 001 · v1 · 14 December 2026

[Read PDF](paper.pdf) · [LaTeX](paper.tex) · [BibTeX](cite.bib) · [Lean coverage](../../lean/README.md) · [Setup](../../VERIFY.md)

### The experiment

Observe both the endpoint and conserved components on a pair of edges. Reverse one input. On the tetrahedron both normalized readings equal one. In every larger connected simple cubic graph supporting a unit flow, there is a vertex-disjoint pair with one reading at most 7/8 and the other at least 9/8. The proof fits in §2.

For a uniform spanning tree of a connected simple cubic graph on $n>4$ vertices, some vertex-disjoint pair of inclusion indicators has covariance at most $-((n+2)/(12n))^2$. The order-dependent bound is attained on a family with unbounded girth. Size eight is an example where it is strict.

### Check it

From this folder run

```sh
python3 replay/check.py
python3 replay/trees.py
```

- [check.py](replay/check.py) checks integer-scaled projection matrices for four graphs, including all 189 edges of the Tutte 12-cage. It also verifies the 720-element orbit used in the covering argument. [Expected output](replay/expected.txt)
- [trees.py](replay/trees.py) counts spanning trees by exact determinants after edge deletions. It covers connected simple cubic graphs through ten vertices with repeated labellings. Search leaves are not counts of isomorphism classes. Through eight vertices it also enumerates tree edge sets. [Expected minima](replay/min.txt)

**Next question.** Which graphs attain the sharp covariance bound?

[All preprints](../../CONTENTS.md) · [History](../../HISTORY.md)
