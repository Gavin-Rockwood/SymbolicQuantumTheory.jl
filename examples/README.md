# Notebook examples

Select an IJulia kernel compatible with the repository manifest, such as
Julia 1.13.2, and run the cells in order. The first cell activates the
project from either the repository root or this directory. If dependencies
are missing, run
`julia --project=. -e 'using Pkg; Pkg.instantiate()'` from the repository root.

If IJulia is installed and Julia 1.13 has no registered kernel, run this
command with Julia 1.13.

```sh
julia -e 'using IJulia; IJulia.installkernel("Julia", "--project=@."; specname="julia-1.13")'
```

## Research notebooks

- [One Gaussian X pulse on a transmon](transmon_x_gate.ipynb) dresses both the energy and charge operators with a Schrieffer–Wolff transformation. Compare QuantumToolbox `sesolve` and Floquet–Magnus predictions. Then time 100 amplitude changes with direct evolution, Magnus, Fer and commutator-free propagation. Check each method against its own projected model and seven 101-state charge simulations. The notebook contains the whole calculation. Its first cell can set up a temporary project using the local checkout if dependencies are missing.
- [Two transmon qubits and a flux-tunable coupler](flux_tunable_transmon.ipynb)
  follows an excitation along two competing paths, predicts where exchange
  cancels and checks that prediction against a multilevel calculation.
  The [figure helper](flux_transmon_figure.jl) uses Julia's standard library.

## Phase 1

- [Spaces and properties](spaces_and_properties.ipynb) compares named spaces and looks up parameterized declarations.
- [Structure selection](structure_selection.ipynb) combines independent structures, queries a parent kind, and selects a metric explicitly.

## Phase 2

- [Points and evaluation](points_and_evaluation.ipynb) evaluates a map at a point and evaluates a map returned by another map.
- [Map composition and signatures](map_composition_and_signatures.ipynb) compares composition groupings, checks injectivity, and declares a slot signature.

## Phase 3

- [Local equations and substitution](local_relations.ipynb) uses a left-inverse equation and carries injectivity through a substitution.
- [Guarded operations](guarded_operations.ipynb) checks pending membership in map evaluation and the nonzero condition for scalar cancellation.
- [SymbolicUtils rules on typed maps](symbolic_rules.ipynb) checks an idempotence premise and distinguishes same-name symbols during matching.

## Phase 4

- [Cartesian products and projections](cartesian_products.ipynb) groups inputs to a map, selects blocks, and applies a product of maps.
- [Compatible pairs and pullbacks](pullbacks.ipynb) compares concrete compatibility checks and resolves a symbolic compatibility equation.

## Phase 5

- [Vector spaces and field-aware linearity](vector_spaces.ipynb) constructs operation maps and checks which scalars pass through a real-linear map.
- [Linear map spaces and coefficients](linear_map_spaces.ipynb) evaluates a family of operators and collects coefficients of ordered map products.

## Phase 6

- [Inner products and completeness](inner_products.ipynb) checks scalar rules and completeness in a selected metric.
- [Bounded maps and adjoints](bounded_maps_and_adjoints.ipynb) checks a composite bound and compares an adjoint with its Riesz expansion.
- [Operator identities and local facts](operator_identities.ipynb) compares two-sided and one-sided cancellation and carries operator properties through local substitution.
- [Restricted adjoint domains](restricted_adjoints.ipynb) keeps unresolved membership visible and checks it with a local assumption.

## Phase 7

The first measurement in a fresh Julia kernel may take a few minutes to compile.

- [Kets, bras, and quantum products](canonical_roles.ipynb) follows a flat product through its roles and compares overlaps with outer products.
- [Symbolic measurement probabilities](symbolic_measurements.ipynb) follows a five-map measurement path and checks its relation to the projected norm.
- [A concrete qubit measurement](qubit_measurement.ipynb) uses exact rational amplitudes and checks the difference between a projection and half the identity.
- [Joint measurement of a Bell state](joint_measurement.ipynb) compares local and joint expectations and checks both probabilities for a projection on one qubit.

## Algebra actions

- [Two bases on one qubit](multiple_bases.ipynb) compares a general ket with the `z` and `x` basis states and checks how one operator acts on each.
- [Changing basis](basis_change.ipynb) converts qubit coordinates in both directions and checks the complex phases of reversed overlaps.
- [Operator matrices](operator_matrices.ipynb) builds matrices from qubit actions and specifies the order of independent systems.
- [Charge cutoff](charge_cutoff.ipynb) selects integer labels and shows why a truncated shift loses unitarity.
- [Ordered algebra](ordered_algebra.ipynb) expands and factors noncommuting products and checks the results against qubit matrices.
- [Substituting operators](substitution.ipynb) replaces `N` by `a + a'` in a Hamiltonian, compares vacuum matrix elements and moves an operator and ket to another oscillator.
- [Operator functions and Taylor polynomials](operator_functions.ipynb) keeps eigenstate coefficients exact, approximates them with `numerical`, and shows how scalar simplification and operator expansion work separately.
- [Ordering operators](operator_ordering.ipynb) traces a charge shift, puts bosonic creation operators first, substitutes a value for a symbolic exponent, and uses `keep_only` and `set_zero` to select whole terms.
- [Resolving the identity](identity_resolution.ipynb) uses `sum(expr, index, domain)` to construct a qubit resolution, hold an infinite charge sum and contract an overlap with a free index.
- [Eigenfamilies and degeneracy](eigenfamilies.ipynb) shows which overlaps follow from an energy equation and which need more information.
- [Simplifying with a declared algebra](algebra_simplification.ipynb) starts with a local eigenaction, then projects independent and correlated states, simplifies beside a held function, and supplies an overlap equation for one calculation.
- [Local rules for products and actions](algebra_actions.ipynb) checks a bundle section law and compares two raising maps on their own state spaces.
- [Spin-½ operator algebra](spin_half.ipynb) declares raising and lowering actions, a commutator, and a matrix element with quantum notation.
- [Angular momentum with structured kets](angular_momentum.ipynb) uses the members of `AngularMomentum` to check symbolic ladder actions, both endpoints, and an exact spin-3/2 transition.
- [Integer charge and a unitary shift](charge_shift.ipynb) compares automatic and held adjoints, checks a hopping matrix element and inspects the quantum and core algebras of one of two transmons.
- [Harmonic oscillator ladder actions](harmonic_oscillator.ipynb) checks the vacuum and the commutator, then defines `N = a' * a` and declares the raising action directly on Fock states.
- [Coherent states](coherent_states.ipynb) displaces the shared Fock and coherent vacuum and checks the exact phase of two successive displacements against its numerical value.

## Many-body systems

- [Simplifying braid words](braid_words.ipynb) checks inverse cancellation, distant exchange and the three-crossing relation.
- [Occupation sectors](occupation_sectors.ipynb) follows boson hopping through a vacuum sector using rectangular blocks.
- [Exchange phases and occupation caps](multiparticle.ipynb) checks the conjugate phases of lowering and raising, then tests what happens at the occupation limit.
- [Local spin commutators](indexed_spins.ipynb) compares the same-site and distinct-site results and resolves a symbolic site equality.
- [Indexed operator sums](indexed_sums.ipynb) binds site and spin labels, then substitutes a finite count and expands the resulting terms.
- [Two fermion modes](two_fermion_modes.ipynb) checks the sign from reversing creation order and constructs a hopping Hamiltonian from lattice bonds.
- [Bosons hopping on three sites](boson_hopping.ipynb) uses sparse occupations and verifies the occupation factors in a selected hopping matrix.

## Density operators

- [Traces and density operators](finite_trace.ipynb) uses `tr` and checks a mixture of qubit projectors.
- [Reducing a Bell pair](bell_reduction.ipynb) shows which qubit remains after `ptrace` and simplifies its two projectors to half the identity.
- [Mixed-state statistics](mixed_state_statistics.ipynb) compares the purity and entropy of a Bell pair, an incoherent mixture and a single-qubit marginal.

## Hamiltonian transformations

- [Ordered products and held integrals](held_dynamics.ipynb) compares two gate orders on a qubit and binds the times in a nested operator integral.
- [Qubit propagators and a driven X gate](propagators.ipynb) builds ordered Dyson and Magnus integrals, checks the pulse-order sign, and derives a resonant gate in a rotating frame.
- [The Fer expansion](fer.ipynb) compares an ordered product of exponentials with independent qubit evolution as the expansion order increases.
- [Commutator-free propagation](commutator_free.ipynb) reuses a compiled step on finer time grids and compares gate errors, Hamiltonian samples and matrix exponentials.
- [Gate subdivision](gate_subdivision.ipynb) splits a pulse at a known switching time and checks adaptive refinement against independent evolution.
- [Reusable qubit pulse coefficients](pulse_coefficients.ipynb) integrates a two-axis drive once and evaluates the resulting gate as the amplitude and duration vary.
- [Polynomial envelopes and harmonics](polynomial_harmonics.ipynb) integrates a ramp with a carrier and handles the zero-frequency case separately.
- [Floquet–Magnus and micromotion](floquet_magnus.ipynb) compares fractional-cycle gates with the exact rotating-frame solution over 1, 10 and 100 periods.
- [The van Vleck expansion](van_vleck.ipynb) compares two choices of periodic frame for a circular drive and checks the physical gate.
- [Compile a shaped pulse once](compiled_pulse_integrals.ipynb) checks a Gaussian drive against independent quadrature, reuses the resulting gate across 100 amplitudes and replays the calculation from YAML. Requires SciMLBase and OrdinaryDiffEqTsit5.
- [Fourth-order Magnus for a driven qubit](interaction_picture_iq.ipynb) compares second- and fourth-order interaction-picture gates for two Gaussian drive quadratures. Check both against direct integration of the lab-frame Schrödinger equation. Requires SciMLBase and OrdinaryDiffEqTsit5.
- [Compiling a two-qubit Hamiltonian](compile_operators.ipynb) checks tensor order, reuses a sparse output buffer across a pulse and shows how to pass native QuantumToolbox operators to `QobjEvo`.
- [Reusable procedures](procedures.ipynb) applies one approximation to two transmon instances. Inspect the oscillator and coefficient definitions in each call’s history, then save and reload the [YAML recipe](transmon_procedure.yaml). A three-mode example uses loops and a conditional to expand the device cosines, then reloads the [multimode YAML recipe](multimode_procedure.yaml).
- [Changing Hamiltonian frames](hamiltonian_frames.ipynb) includes the derivative of a rotating frame and checks a second-order commutator expansion.
- [Commutator closure](commutator_closure.ipynb) derives a spin rotation, compares automatic and explicit frame derivatives, and applies displacement and squeezing to an oscillator.
- [Supplying a generator](generator_frames.ipynb) compares the transformed Hamiltonian and observable for the same time-dependent rotation.
- [Dispersive coupling of two qubits](dispersive_pair.ipynb) calculates the Schrieffer–Wolff level shifts and transforms a local observable with the same generator.
- [Algebraic exchange](algebraic_exchange.ipynb) uses two oscillator algebras to derive the frequency shifts and the transformed number operator without selecting a basis.
- [Retaining exchange](retained_exchange.ipynb) conserves total occupation while removing pair creation and annihilation.
- [Rotating frame and RWA](rotating_frame_rwa.ipynb) shows the exact rotating Hamiltonian, the counter-rotating terms and the static approximation.
- [Driven Schrieffer–Wolff](driven_sw.ipynb) computes a detuning-dependent level shift, transforms an observable and keeps a resonant drive.
- [Lab gates from driven Schrieffer–Wolff](driven_sw_gate.ipynb) uses the frame at both endpoints and checks each order against an exact rotating-frame gate.
- [One excitation shared by two modes](perturbation.ipynb) computes a dressed state, checks its normalization and finds the second-order energy shift.
- [Kerr oscillator shifts](dispersive_kerr.ipynb) follows virtual transitions from selected occupations and checks the vacuum and excited-state shifts.

## Tensor products

- [Formal traces of linear maps](core_trace.ipynb) takes a scalar trace and removes a keyed tensor factor without selecting a basis.
- [Tensor rules for two transmons](tensor_actions.ipynb) embeds operators on two factors and checks an asymmetric calculation with labelled factors.
- [Two transmons with joint quantum expressions](two_transmons.ipynb) checks which systems an operator requires, calculates a charge coupling and applies a local shift.
- [Generate a core map from a joint expression](generate_map.ipynb) compares the generated map with explicit indexed tensor maps and evaluates it using local charge rules.

## Map diagrams

- [Map diagrams](map_diagrams.ipynb) compares a bare map signature with its path, traces point images, and compares two paths in a square.
- [Map and space structure](diagram_structure.ipynb) expands a charge map, inspects a space and point, and renders a linearity law with optional TikZ.
- [Structure graphs with shared spaces](structure_graphs.ipynb) shows the shared target in a pullback and the distinct systems in a joint quantum map.

For offline HTML with text outlines in place of Mermaid, set the output priority when exporting.

```sh
jupyter nbconvert --to html \
  --NbConvertBase.display_data_priority=image/svg+xml \
  --NbConvertBase.display_data_priority=text/latex \
  --NbConvertBase.display_data_priority=text/plain \
  examples/diagram_structure.ipynb
```
