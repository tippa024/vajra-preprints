# Lean proof index

Use Lean **4.24.0** with its bundled Std. Run `python3 verify.py lean` from the repository root. The [declaration map](coverage.json) is the machine-readable inventory.

| Paper | Checked in Lean | Proved in the manuscript |
| --- | --- | --- |
| [001](../preprints/001-unit-flows/) | [Flow](Flow.lean) proves the arbitrary-size graph argument for the scalar kernel, the sharp table arithmetic, two sign readings and a stability step. [Spanning](Spanning.lean) and the tail lemma check selected inequalities. | Passage from vectors to the kernel, projection formula, triangle decomposition, covering construction and complete tree theorem. |
| [002](../preprints/002-memory/) | [Memory](Memory.lean) proves the scalar floor, the finite spectral mass and half-memory estimates and the curvature implication. | Thermal witness, localization, double commutator and operator limits. |
| [003](../preprints/003-current/) | [Current](Current.lean) proves cancellation of the harmonic, an algebraic equality case, the two-range comparison and filter inequality given the displayed analytic inputs. | Band calculation, Gaussian law, work expansion, calculus of the optimum and numerical value of the root. |
| [004](../preprints/004-balance/) | [Balance](Balance.lean) proves finite ladder rigidity at arbitrary length from the normalized recurrence, a third-setting error bound, counting and two stability steps. | Power-law selection, complementary matrices, graph support, classification and translation from the tests to the recurrence. |

## Reading the declarations

- In 001 the kernel is four times the oriented scalar product. Unit length, symmetry, reversal and conservation become the four fields in `Kernel`. The proof uses no positivity assumption. The graph type expresses connectedness as closure under adjacency from an arbitrary vertex. Power readings use units of 1/8. The tail lemma uses units of 1/16.
- In 002 a list of lines has nonnegative masses and signed frequencies. The cutoff passed to `lowBand` is a squared frequency. The function passed to `halfMemory` satisfies the pointwise cosine bound in the paper.
- In 003 `a` is the squared phase amplitude and `S` is the squared signal-to-noise ratio. The proof of `minimum` takes the two trigonometric comparisons as hypotheses.
- In 004 `f 0` is the first permitted crossing strength squared after normalization. `f L` is the first forbidden one.

The runner compiles all five files and checks each mapped declaration's printed axiom report against `propext`, `Classical.choice` and `Quot.sound`. There is no claim of end-to-end formalization of a paper.

[Verification instructions](../VERIFY.md) · [Result index](../CONTENTS.md)
