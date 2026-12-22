# Verification

The [proof index](lean/README.md) records which arguments have Lean proofs. Papers 001–004 and 012–015 use Lean 4.24.0. Papers 005–011 use Lean 4.35.0 and carry their own source files and axiom reports. Paper 009 also includes [reduced observations and synthetic inputs](preprints/009-nodes/replay/DATA.md).

## Check a checkout

Use Python 3.12 with assertions enabled. Run from the repository root.

```sh
python3 verify.py index hashes
python3 -m pip install -r requirements.txt
python3 verify.py exact numerical
```

| Command | What runs |
| --- | --- |
| `python3 verify.py index` | Check the fifteen article records, local links and 74 stored axiom reports for 005–011 and 18 for 012–015. |
| `python3 verify.py hashes` | Compare distributed files with [SHA256SUMS](SHA256SUMS) before any rebuild. |
| `python3 verify.py exact` | Compare three finite enumerations against their expected outputs. |
| `python3 verify.py numerical` | Run the remaining 45 scripts, including symbolic calculations, finite examples and numerical experiments. |

The replay driver sets the working directory to the script’s folder and limits BLAS threads. Allow a few GB of memory. The programs use tolerances for floating point comparisons. Some print diagnostics for comparison with a paper. To run one calculation, use the commands in that paper’s folder.

## Compile the proofs

With [elan](https://github.com/leanprover/elan) installed, the working directories select the compiler. For the 45 declarations in 001–004 and 012–015, run

```sh
elan toolchain install leanprover/lean4:v4.24.0
python3 verify.py lean
```

For 005–011, the [Lake project](lean/series/lakefile.toml) pins Mathlib to commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. Prepare the dependency cache once.

```sh
elan toolchain install leanprover/lean4:v4.35.0
(cd lean/series && lake update && lake exe cache get)
python3 lean/check_series.py
```

The second runner checks seven Std files and four Mathlib files. It compares each compiler report with the [declaration map](lean/series/coverage.json) and permits only `propext`, `Classical.choice` and `Quot.sound`. The release was checked with a prebuilt dependency cache and the runner’s offline `--setup` option. For a prepared cache this takes a Lake module setup JSON under the cache project’s `setup/` directory. The runner sets the module name separately for each input.

`python3 lean/check_series.py --reports` checks the published reports without compiling. The [hosted workflow](.github/workflows/verify.yml) runs this inventory check, the 4.24 compiler and the Python replays. Fresh compilation of the 4.35 sources is a separate command.

## Rebuild a paper

Install XeLaTeX, TikZ, AMS math and theorem packages, fix-cm, geometry, booktabs, graphicx, xcolor, tabularx, fancyhdr, fontspec and hyperref. The new papers use Noto Serif, Noto Sans and DejaVu Sans Mono. Keep the vector figures beside each TeX source. Run, for example,

```sh
python3 build.py 5 6 7 8 9 10 11 12 13 14 15
```

Omit the numbers to rebuild all fifteen. The build runs twice in a temporary directory with shell escape disabled. PDF bytes can vary with font and TeX versions.

## Research record

**Vajra Institute** is the author. AI assistance was used to develop arguments, write and edit manuscripts, implement Lean proofs and run computations. These are preprints. Publication records the claims and their supporting materials. Independent verification and prior-work pointers are welcome.

For an issue, include the article ID, version or commit, the first disputed step, and a reproducible example if possible. For code problems also include the command, compiler or interpreter version and first error.

[Result index](CONTENTS.md) · [History](HISTORY.md)
