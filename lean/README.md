# Lean proof index

For 001–004 use Lean **4.24.0** with its bundled Std. Run `python3 verify.py lean` from the repository root. The [declaration map](coverage.json) is the machine-readable inventory.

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

The original runner compiles these five files and checks each mapped declaration's printed axiom report against `propext`, `Classical.choice` and `Quot.sound`. There is no claim of end-to-end formalization of a paper.

## Per-paper proofs for 005–011

The [second map](series/coverage.json) includes the original 74 declarations in eleven files. Each paper carries its sources and compiler reports in its own replay directory. Run `python3 lean/check_series.py --reports` to inspect the stored inventory. For fresh compilation use the [pinned Lean 4.35.0 setup](../VERIFY.md).

| Paper | Lean files and checked statements | Manuscript arguments |
| --- | --- | --- |
| [005](../preprints/005-lapse/) | [Clock](../preprints/005-lapse/replay/Clock.lean) — Axis separation and the Hessian argument, including the missing direction for five axes. | The jet comparison, integration of the lapse equation, odd sector and electromagnetic classification. |
| [006](../preprints/006-plane/) | [Pivot](../preprints/006-plane/replay/Pivot.lean) — Both inverse products and the determinant of the scaled integer matrix. | Symplectic reduction, the midpoint construction, local inversion and Hamiltonian interpretation. |
| [007](../preprints/007-corner/) | [Corner](../preprints/007-corner/replay/Corner.lean) — Mixed differences, polarization and calibration identities for the corner construction. | The link fixed point, first variation, reduced evolution and stability estimate. |
| [008](../preprints/008-angle/) | [Areas](../preprints/008-angle/replay/Areas.lean), [Recovery](../preprints/008-angle/replay/Recovery.lean), [Renewal](../preprints/008-angle/replay/Renewal.lean), [Selection](../preprints/008-angle/replay/Selection.lean) — Area projectors, recovery identities, detuning, dimension factors and routing weights. | Identification of a shared calibration, the observer comparison and the hypotheses relating the devices. |
| [009](../preprints/009-nodes/) | [Tide](../preprints/009-nodes/replay/Tide.lean) — Polynomial expansion of the coplanarity determinant and the scalar certificate inequality. | Geometric inversion, limiting argument, sensitivity and the interpretation of the reduced fits. |
| [010](../preprints/010-figures/) | [Origin](../preprints/010-figures/replay/Origin.lean) — Triplet Gram matrix, diagonal cost, exchange eigenvalues, alternating transitions and the split-channel identity. | Sharp weighted minimum, equality geometry, harmonic projection and contraction. |
| [011](../preprints/011-stiffness/) | [Matter](../preprints/011-stiffness/replay/Matter.lean), [Spin](../preprints/011-stiffness/replay/Spin.lean) — Integer moment inequalities, colour counts, quartic signs, finite velocity matrices and transition charges. | Adiabatic response, source dynamics, the arbitrary-length chain estimate and comparison with external measurements. |

[Verification instructions](../VERIFY.md) · [Result index](../CONTENTS.md)

## 012–015 · Lean 4.24.0

Run `python verify.py lean` from the root. The [inventory](returns.json) includes 18 declarations for 012–015. Each source and compiler transcript is kept in its own paper folder.

| Paper | Checked algebra | Other arguments in the paper |
| --- | --- | --- |
| [012](../preprints/012-interference/) | [Claims](../preprints/012-interference/replay/Claims.lean) · The hollow determinant expansion, triple-product coefficients, imaginary complement, Heron factorization and conditional detuning identity. | The operational interpretation, matrix reconstruction, sharp optimizer and propagation hypotheses. |
| [013](../preprints/013-durations/) | [Claims](../preprints/013-durations/replay/Claims.lean) · Filter factorization, elimination and the action on selected powers. | Heat coefficients, asymptotic estimates, physical assumptions and the independent torus response. |
| [014](../preprints/014-interior/) | [Claims](../preprints/014-interior/replay/Claims.lean) · Scalar Schur and derivative identities, displacement cancellation and the last deletion inequality with the surviving leverage as h. | Matrix proofs, dynamical counterexample, equality case and finite spectral example. |
| [015](../preprints/015-erasure/) | [Claims](../preprints/015-erasure/replay/Claims.lean) · Filtered fixed point, momentum differences, beam cancellation, drift coefficient and scaled trace arithmetic. | Limiting dynamics, lapse choice, Lorentz group argument and the spatial commutator test. |

## 016–019 · Two compilers

Preprint 016 adds 9 declarations to the [Std inventory](returns.json) with Lean 4.24.0. Preprints 017–019 add 39 to the [Mathlib inventory](series/coverage.json) with Lean 4.35.0. Every proof file has a plain text report from the pinned compiler. See [verification](../VERIFY.md) for both commands.

| Paper | Checked in Lean | Analytical or numerical work |
| --- | --- | --- |
| [016](../preprints/016-links/) | [Links](../preprints/016-links/replay/Links.lean) · All eight eigenvectors, their Gram and deficit matrices, an inverse minor of the commutator, the filter factor and the range criterion. | Pulse synthesis, spinor classification and unitary completion. The speed statement assumes the indicated isometric reading. |
| [017](../preprints/017-counts/) | [Counts](../preprints/017-counts/replay/Counts.lean) · The finite probability bounds, factorization, signed product, determinant penalty and recurrence ratio. | Monotonicity under convolution, Fourier asymptotics, wave construction and the mixed-derivative inverse problem. |
| [018](../preprints/018-volume/) | [Volume](../preprints/018-volume/replay/Volume.lean) · The determinant pencil, moment sign, six directions, rank implication, contraction arithmetic and electromagnetic identities. | Functional bracket, local Hamiltonian classification, geometry of the immersion and grid analysis. The wave run is a transverse reduction. |
| [019](../preprints/019-binding/) | [Binding](../preprints/019-binding/replay/Binding.lean), [Clocks](../preprints/019-binding/replay/Clocks.lean) · Exponential domination, subtraction, the spectator term, scaling identities, clipping estimates, variational inequalities, ball bound and mass shell. | Spectral expansion, Laplace transform, localization, existence and stress argument. Binding uses the stated neutral functional in a fixed Einstein frame. |
