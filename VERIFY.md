# Verification

The papers contain the mathematical arguments. [Lean coverage](lean/README.md) lists the portions checked by the proof assistant. The seven accompanying programs check exact finite cases or numerical predictions under the specified models. No observational data enter these results.

## One command

Install Python 3.12, Lean 4.24.0 and the [Python dependencies](requirements.txt). With elan, `elan toolchain install leanprover/lean4:v4.24.0` supplies the pinned Lean compiler. From the repository root run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The checks run offline after installation. Use an ordinary Python interpreter with assertions enabled. The largest two-band example needs working space for several complex arrays. Allow a few GB of free RAM.

| Command | Purpose | Requirements |
| --- | --- | --- |
| `python3 verify.py index` | Check paper records, titles, bylines and local links | Python |
| `python3 verify.py lean` | Compile the five proof files and inspect the 27 mapped declarations | Python and Lean |
| `python3 verify.py exact` | Compare the two graph programs and the counter program with their exact outputs | Python |
| `python3 verify.py numerical` | Check two thermal calculations and two current calculations | Python, NumPy and SciPy |
| `python3 verify.py hashes` | Compare the distributed files with [SHA256SUMS](SHA256SUMS) | Python |

The default command runs the first four. Check the hashes on an unmodified checkout. PDF byte identity can change across TeX versions. For the numerical calculations, the programs assert tolerances. Last digits can vary with the linear algebra implementation.

## Rebuild a paper

The sources use XeLaTeX, TikZ, AMS math and theorem packages, geometry, booktabs, graphicx, xcolor, fancyhdr and hyperref. With those installed run

```sh
python3 build.py 3
```

Omit the number to rebuild all four. Each source is self-contained. Each article directory includes a PDF, TeX file, citation and replay notes.

## Research record

**Vajra Institute** is the author. AI assistance was used to develop arguments, write and edit manuscripts, implement Lean proofs and run computations. These are preprints. Publication records the claims and their supporting materials. Independent verification and prior-work pointers are welcome.

For an issue, include the article ID, version or commit, the first disputed step, and a reproducible example if possible. For code problems also include the command, compiler or interpreter version and first error.

[Result index](CONTENTS.md) · [History](HISTORY.md)
