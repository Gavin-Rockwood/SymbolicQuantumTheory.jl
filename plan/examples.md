# Worked notebook contract

The [twelve worked notebooks](../examples/README.md) follow the approved Bell correlations and transmon spectrum pilots. The ledger records the original collection.

## What earns a notebook

A reader should be able to say what they learned about a system, point to the result that convinced them, and change an input to test their understanding. A new notebook needs a distinct question, a calculation worth interacting with, and a check that could reveal a wrong answer. Before adding one, identify the closest existing study and explain why changing its parameters or adding a section would obscure its question.

- Use a guide or Core article for a method, syntax choice, mathematical construction or isolated caveat. Put regression cases and exhaustive argument checks in tests. Keep timing infrastructure in benchmarks.
- Use a worked article for a short calculation someone can finish in the browser. Articles remain independently readable and runnable under the [documentation plan](documentation.md). Link to the relevant section for deeper theory.
- Use a notebook for an investigation. A reader should benefit from changing the model, repeating a calculation or inspecting intermediate expressions. One study can draw on several articles. Keep experimental variants in demos while the conclusion is unsettled.
- A new feature creates no obligation to add a notebook. Include it in a study only where the reader needs it to answer the question. Record useful material left out of the main calculation in its guide or tests.

## Review of the original collection

A static review of all 79 notebooks found 55 with at most four code cells and 65 with at most six, counting setup. 75 contain assertions. Preserve the checks that establish a physical or mathematical result. 71 contain saved output. Cell counts and saved results establish neither runtime nor correctness.

Three concentrations explain most of the navigation problem. The early phases teach individual mathematical operations, the qubit notebooks redeclare similar systems for each observable, and the pulse notebooks change methods while asking closely related questions. At the other extreme, the transmon X-gate notebook has 62 code cells and combines calibration, convergence, approximation orders, timing and sweeps. Give that study a short route to one gate comparison, then let readers opt into the larger sweep.

The original index covered every notebook. Nine omit an explicit project activation, twelve call the internal `SymbolicQuantumTheory.compile`, two include local plotting scripts, and the X-gate notebook contains package installation code. The new studies use public interfaces and inline their helpers. The three coupler demos are research sources. Their private setup and intermediate variants do not become prerequisites.

## Notebook style guide

**Read the results with the calculations folded.** Expand a section to see how a result was obtained. Keep the full investigation in one `.ipynb`.

### Outline

Use one Markdown cell per heading. Use ordinary Markdown nesting so VS Code can fold each section. Give calculation and result headings **the same depth**. Folding a calculation must leave its result visible.

```text
# When does the oscillator approximation break down?
  One sentence naming the observable and comparison.
## Setup
## Parameters
## Algebras
## The system
### Build the charge model
### Charge Hamiltonian
## Oscillator approximation
### Procedures
#### to_boson
### Calculate the transition
### Transition frequency
## Charge-basis comparison
### Run the cutoff sweep
### Gap error versus cutoff
```

Choose headings that fit the calculation. Use `##` for stages, `###` for work and results, and `####` for individual procedures or longer helpers. Setup and definitions can stand alone. Keep editable inputs easy to find when the rest is folded.

### Cell pattern

Each block below represents a separate notebook cell. Here `E₀` and `E₁` are energies divided by Planck's constant, in GHz.

```markdown
### Calculate the transition
```

```julia
ν₀₁ = simplify(E₁ - E₀, facts; expand=true);
```

```markdown
### Transition frequency (GHz)
```

```julia
ν₀₁
```

Use a trailing semicolon to suppress intermediate output. Save expensive results under meaningful names. A display cell reads a saved value, formats a table or shows a figure. Rerunning it must never repeat a solve, expansion or sweep. Keep assertions and test-only setup in the test suite. For a comparison, display the prediction, reference and error together.

### Writing and presentation

- Open with the question. Use one or two sentences per idea. Explain a choice, assumption or surprising result. Let readable Julia carry the mechanics.
- Define symbols and units once. Keep the equation and code notation aligned. Reserve `ω` for angular frequency and `f` or `ν` for ordinary frequency.
- Put editable inputs, cutoffs and subsystem order near the top. Define each once. Use visible algebra instances such as `q.X` and `b.fock(0)`.
- Show the defining equation before an approximation. State the controlling scale and the terms discarded. Keep exact expressions until numerical evaluation.
- Show one useful output per display cell. Prefer rendered equations, compact tables and plots with labelled axes. Suppress logs, timing dumps and solver internals.
- Render Markdown tables as HTML with `HTML(repr(MIME"text/html"(), table))`. Returning a Markdown table directly can send a LaTeX `tabular` environment to KaTeX, which cannot render it.
- Show the physics through an observable, a limiting case or a reference comparison. Let readers change the inputs freely.
- End with a short conclusion and one parameter change the reader can try. Give a second setting that demonstrates the limitation.

### Style review

Fold the work sections and read the notebook from top to bottom. Can you identify the question, inputs, main result and check? Expand one calculation. Can you find every definition in the notebook? Rerun its display cell. Does the output appear without doing the work again?

## Execution and review

- Each notebook stands alone in a fresh Julia kernel. Include prerequisites and setup instructions in the notebook. Locate the checkout from the repository root or notebook directory. Activate the documented project and use the checked-out SQT. Run All should work offline after setup, without installing packages or changing the checkout.
- Use exported interfaces, including `@operator` with properties, `to_numeric` for a value and `prepare_numeric` for repeated evaluations. Make tensor order explicit when comparing vectors or matrices. Use the formal map layer when it is the subject. If the public API cannot express a step, record that gap before migrating it.
- Keep all inputs, helpers, calculations, plotting code and figures inside the notebook. No external scripts, data downloads, prebuilt figures or companion recipes. For a file-format lesson, create the file from inline data in a temporary directory and verify the round trip. Seed stochastic examples.
- Make the default run produce the promised result. Put expensive convergence grids and timing repetitions behind one clearly labelled switch. Verify the extended path before publishing its figures. Report dimensions, truncation, solver tolerance and precision. Compare methods on the same input and reference. Distinguish target fidelity from agreement with a reference. Report full setup-to-result time separately from repeated evaluation, with compilation and reuse stated.
- Save compact, freshly executed teaching outputs for readers on GitHub. Clear errors, transient logs, private paths and redundant output. Generate any published plot from the stated inputs. Review the rendered notebook for legibility, equation delimiters, output order and plot labels. The site build continues to use its own executable articles and checked assets.
- For each replacement record Julia and package environment, clean-kernel default run, changed-input run, reference result, tolerances, elapsed time, and any extended run in the review. Check links and article agreement. A source scan or a saved output alone cannot certify execution.

## Worked studies

These twelve questions are a starting collection. Bell correlations and transmon spectrum are the entry points. Each row specifies a result and a meaningful check or variation. Names match the notebook filename stems.

| Study | Reader's question | Evidence to finish with |
| --- | --- | --- |
| `bell_correlations` | How can two individually random qubits agree? | Predict joint and marginal probabilities, rotate one measurement basis and compare the correlation with the reduced-state prediction for local measurements. |
| `angular_momentum` | Where do the ladders stop for arbitrary spin? | Derive the two-label action, build one multiplet, check the Casimir and compare half-integer and integer spin. |
| `maps_and_domains` | When is moving an operator across an inner product justified? | Follow one composition through its diagram, compare a bounded example with a restricted domain and identify the missing premise. |
| `coherent_states` | What survives when two displacements are reversed? | Derive the phase, compare the two orders on the vacuum and check the collinear limit. |
| `transmon_spectrum` | When is a transmon well approximated by a nonlinear oscillator? | Extract the gap and anharmonicity from a reusable symbolic procedure, compare with converged charge spectra, then vary the energy ratio. |
| `tunable_coupler` | Where does exchange switch off? | Derive the competing amplitudes, track the dressed modes and compare the cancellation point with a multilevel flux sweep. |
| `driven_qubit` | When does a rotating frame predict the lab gate accurately? | Derive the frame term, compare the RWA and a correction with direct evolution, reconstruct the lab gate and vary detuning. |
| `pulse_sweep` | How much of a shaped gate calculation can be reused? | Prepare scalar integrals once, compare several amplitudes with direct evolution and test a duration ending between carrier periods. |
| `transmon_x_gate` | Which transmon model gives a fast, accurate X gate? | Calibrate one Gaussian pulse, compare logical gates to a converged charge reference, and identify the fastest model meeting a stated error target. |
| `lattice_transport` | How does closing a chain change its response? | Build the same hopping model with open and periodic boundaries, check continuity and compare stiffness with a flux twist. Plot a frequency sweep in a sector with a unique ground state. |
| `anyon_exchange` | When can exchange be described by a phase? | Contrast an ordered Abelian exchange with two Fibonacci braid orders in a fixed fusion basis. Verify a braid relation and exhibit an order-dependent amplitude. |
| `toric_code` | How do local checks encode two logical qubits on a torus? | Build the eight edge qubits, count independent checks over GF(2), and predict an error syndrome before checking the Pauli action. |

## Migration ledger

Every original notebook stem has one primary destination below. A study inherits the useful result and the checks that support it. Rebuild the narrative around the question instead of appending the old cells. The guide rows preserve standalone techniques in short form. Use the original revision for exact reproductions of earlier checks. The last row of the proposed shelf starts from the existing lattice and CSS tests.

| Destination | Current stems |
| --- | --- |
| Bell correlations | bell_reduction, joint_measurement, mixed_state_statistics, qubit_measurement, symbolic_measurements, multiple_bases, basis_change, spin_half |
| Angular momentum | angular_momentum, algebra_actions, indexed_spins |
| Maps and domains | bounded_maps_and_adjoints, restricted_adjoints, inner_products, map_composition_and_signatures, map_diagrams, diagram_structure |
| Coherent states | coherent_states, harmonic_oscillator, operator_identities |
| Transmon spectrum | charge_shift, charge_cutoff, operator_functions, operator_ordering, substitution, procedures |
| Tunable coupler | flux_tunable_transmon, two_transmons, algebraic_exchange, dispersive_pair, dispersive_kerr, retained_exchange, perturbation |
| Driven qubit | rotating_frame_rwa, hamiltonian_frames, generator_frames, commutator_closure, driven_sw, driven_sw_gate, floquet_magnus, van_vleck |
| Pulse sweep | propagators, held_dynamics, interaction_picture_iq, pulse_coefficients, compiled_pulse_integrals, polynomial_harmonics, gate_subdivision, commutator_free, fer |
| Transmon X gate | transmon_x_gate |
| Lattice transport | boson_hopping, two_fermion_modes, occupation_sectors, indexed_sums |
| Anyon exchange | multiparticle, braid_words |
| Core articles on spaces, maps and products | spaces_and_properties, points_and_evaluation, structure_selection, vector_spaces, linear_map_spaces, cartesian_products, pullbacks, tensor_actions, structure_graphs |
| Core articles on relations, algebras and traces | guarded_operations, local_relations, symbolic_rules, ordered_algebra, core_trace |
| Usage Guide on states, representations and sums | canonical_roles, eigenfamilies, identity_resolution, operator_matrices, finite_trace, generate_map |
| Usage Guide on rewriting and numerical evaluation | algebra_simplification, compile_operators |

## Verification record

The [original collection](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/tree/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples) preserves the earlier studies and their plotting helpers. The 19 downloads in [the site inventory](../docs/pages.jl) come from [frozen copies](../docs/reference/examples). The YAML recipes moved to [procedure test fixtures](../test/fixtures/procedures).

Checked on Julia 1.13.2 with the local SQT checkout. The optional solver project included Symbolics 7.46.0, OrdinaryDiffEqTsit5 2.2.1, SciMLBase 3.64.0 and QuantumToolbox 0.52.0. Times are approximate seconds for default runs on the review machine. Several smaller studies used minimal compilation. Use the timing cells for warmed model comparisons.

| Study | Seconds | Default and changed-input checks |
| --- | ---: | --- |
| Bell correlations | 10 | Both marginals stay at one half as the correlation goes from 0.5 to zero at a right angle. |
| Angular momentum | 48 | With normal optimization, the ladder calculation took 19.77 s cold and 64 ms on repeat. The Casimir is 3.75 at spin 3/2 and 2 at spin 1. |
| Maps and domains | 14 | The membership premise discharges one domain condition. Verify the scalar pairing again with −1 + 2i. |
| Coherent states | 14 | Reversing the order reverses the phase. Collinear displacements give zero phase. |
| Transmon spectrum | 16 | Charge cutoffs agree within 1e−9 GHz. Adding a ratio of 30 gives a 3.60342 GHz gap. |
| Tunable coupler | 21 | Both paths give a zero at 0.25909 against the multilevel value 0.25982. Increasing the direct coupling shifts the latter to 0.27110. |
| Driven qubit | 24 | Corrected lab gate error falls below 0.003 at resonance and detuning 0.12. |
| Pulse sweep | 28 | Peak error is 0.00323 at 1.25 cycles and 0.00225 at 1.45 cycles. |
| Transmon X gate | See timing table | Four-level projection error stays below 1e−5 for both 35 ns and 25 ns pulses. |
| Lattice transport | 21 | Weakening the closing bond reduces stiffness from 1.864 to 1.322. The open chain has zero stiffness within numerical precision. |
| Anyon exchange | 26 | Both initial channels satisfy the braid relation and give order-dependent amplitudes. |
| Toric code | 20 | The edge 2 X error flips two faces. An edge 1 Y error flips two stars and two faces. |

For future changes, time the first calculation in a fresh Julia process with normal compilation. Record repeat timings separately. Rerun the default and changed settings, check the folded outline and saved outputs, and verify all affected index and article links. Keep existing download URLs stable.
