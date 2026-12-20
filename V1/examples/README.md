# Example notebooks

Each notebook runs independently in an IJulia kernel. Start it in the repository
root or the examples directory and run its cells in order. The first code cell
activates the project. Saved results use the same aligned LaTeX display format
across the notebooks.

Start with the notebook's learning goal and prerequisites, then read the
short explanation above each calculation. The main cells show the inputs
and resulting expressions. Optional verification cells provide independent
checks, and the closing exercise suggests one change to make and predict.

| Notebook | What it works through |
| --- | --- |
| [Algebra and states](algebra_and_states.ipynb) | Pauli products, ordered expansion, oscillator bases and state families, overlaps and partial traces |
| [Typed maps and geometry](typed_maps_and_geometry.ipynb) | Typed composition, relations, all nine Pauli products in matrices, weighted sections and operator realizations |
| [Composites and Fock statistics](composites_and_fock.ipynb) | Occurrences, direct sums, duality, finite Fock spaces, parity and formal field accumulations |
| [Theory extensions](theory_extensions.ipynb) | Algebraic states, lattice and field declarations, transport, locality, affine pullback and semilinear modules |
| [Custom algebras](custom_algebras.ipynb) | Declare oscillator, Pauli, and single-mode fermion relations and check them with matrices |
| [A transmon from scratch](transmon_from_scratch.ipynb) | Standalone charge algebra, directed translations, symbolic Hamiltonian action, and charge-basis diagonalization |
| [Hydrogen and orbital eigenstates](hydrogen_coordinates.ipynb) | Cartesian–spherical transport, orbital quantization, custom joint eigenstates, and separated radial action |
| [Series and calculus](series_and_calculus.ipynb) | Ordered power series, typed differentiation and a prescribed similarity transform checked against direct matrix exponentials |
| [Static Schrieffer–Wolff](schrieffer_wolff.ipynb) | Spin and dispersive spin–oscillator examples, typed block models and transformed observables |
| [Nonlinear and multimode oscillators](occupation_and_multimode.ipynb) | Occupation shifts, Kerr and exchange corrections, and tests for occupation-dependent resonances |
| [Driven and resonant models](driven_and_resonant.ipynb) | Time-dependent frame connection, harmonic drives, partial elimination and a three-mode tunable coupler |
| [QuantumDevices effective models](quantumdevices_effective_models.ipynb) | Charge-basis transmon–resonator sideband and tunable-coupler models, with matrix benchmarks and validity diagnostics |
| [Yan et al. tunable-coupler walkthrough](yan_tunable_coupler_derivation.ipynb) | A short example of substitutions, ladder expansions, and the effective exchange |

The [semantics guide](../docs/src/semantics.md) describes the assumptions of
individual operations. The [coordinate transformation guide](../docs/src/coordinate_transformations.md)
and [Schrieffer–Wolff guide](../docs/src/schrieffer_wolff.md) document the two
main transformation workflows.

For the backend compatibility audit, see the [migration record](../docs/development/migration_progress.md)
and [release notes](../docs/development/pre_1_0_release_notes.md).
The [future roadmap](../docs/development/future_roadmap.md) tracks geometry and
analysis beyond the contracts demonstrated here.
