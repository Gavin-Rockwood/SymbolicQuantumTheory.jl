# SymbolicQuantumTheory.jl redesign handoff

## Start here

**Current research.** [Live sequence predictions for QuantumDevices](quantum/qd_sequences.md)
is the proposed first application of [analytical dynamics](quantum/qd_dynamics.md).
The [first notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/held_dynamics.ipynb) checks gate ordering
and nested time integrals. The [propagator notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/propagators.ipynb)
checks Dyson and Magnus [expansions](quantum/held_dynamics.md#expansions).
The [pulse example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/pulse_coefficients.ipynb) separates
fixed operators from scalar pulse integrals and evaluates polynomial
envelopes. The [compiler example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compile_operators.ipynb)
uses ordered systems and local matrices to build a reusable numerical
operator in SQT. A1–A3 now compile ordered scalar integrals for
[smooth pulses](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compiled_pulse_integrals.ipynb).
A4 adds [interaction-picture dynamics](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/interaction_picture_iq.ipynb)
and a graded Magnus recurrence with shared scalar histories.
A5 adds [saved pulse recipes](../docs/guide/procedures.md#replay-a-pulse-calculation)
and a [measured batch of 100 gates](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb).
Use the comparison with the same projected model to check the expansion.
Use the full charge reference when selecting the model.
B1 integrates [polynomial harmonics](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/polynomial_harmonics.ipynb)
over arbitrary endpoints. It handles zero and cancelling frequencies
and leaves unresolved frequencies held.
B2 adds [Floquet–Magnus and micromotion](../docs/guide/floquet.md)
through four Magnus terms. The [circular drive](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/floquet_magnus.ipynb)
checks both endpoint phases and accumulated error across 100 cycles.
B3 adds [van Vleck](../docs/guide/van-vleck.md) through second order
in inverse frequency. Its [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/van_vleck.ipynb)
compares reconstructed gates in both gauges at the same endpoints.
B4 uses [driven Schrieffer–Wolff](../docs/examples/driven.md#predict-the-gate-in-the-lab-frame)
for lab-frame gates. The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/driven_sw_gate.ipynb)
checks both endpoint transformations through fourth order.
C1 adds the [Fer expansion](../docs/guide/fer.md) for a single held interval.
The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/fer.ipynb) checks the product order and gate
error as the pulse amplitude changes.
C2 adds [commutator-free propagation](../docs/guide/commutator-free.md).
The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_free.ipynb) reuses the compiled
step on progressively finer grids and checks both orders against an exact gate.
C3 adds [fixed and adaptive gate subdivision](../docs/guide/commutator-free.md#Let-the-grid-refine-itself).
The [phase-jump example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/gate_subdivision.ipynb) preserves
the switching time and compares both methods with the exact gate.
The [pulse workflow comparison](../docs/examples/transmon-x-gate.md#which-pulse-workflow-should-i-reuse)
times nine methods across 100 amplitude updates. Four-level CF4 and
four-level direct evolution passed both error targets. CF4 was faster
for the batch. Caching small dense matrices at compilation and using a
typed grid reduced cumulative CF4 allocations from 1.15 GB to 0.77 MB
on 100 amplitudes. Check the same tradeoff on [sequences](quantum/qd_sequences.md).
QD integration is pending. Defer leakage.

**Mathematical background (paused).** The [core draft](core/algebra/presentations.md#a-group-its-operators-and-their-linear-combinations)
separates a presented group, a representation and the induced operator
algebra. Start with the two swap assignments in the [braid article](../docs/examples/braid-words.md).
They satisfy the same braid relations but disagree on the square of a
generator. Keep representation-specific laws local and prepare quantum
rules at declaration time. Revisit the core design before implementation.

**Next many-body work.** [F2e, braid words](quantum/many_body.md#abstract-braid-relations)
uses the indexed operator machinery. The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/braid_words.ipynb)
shows which exchanges commute. [F2f](quantum/many_body.md#a-representation-on-fusion-states)
will give those operators an action on a fusion basis. Lattice geometry
stays in F2g.

**Occupation sectors.** The [sector notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/occupation_sectors.ipynb)
and [cutoff example](../docs/examples/occupation-sectors.md) use
`operator_matrix(A, target, source)`. A sector selects coordinates on
its parent system. Keep paths through intermediate totals when taking
the block of a product. A local cap changes the ladder actions.

**Canonical simplifier.** [Stages 0–5](quantum/simplifier_implementation.md#stage-5-verification)
are complete. Both public overloads use one scheduler. Traces share
the factored traversal. Keep the [projection](../benchmark/simplifier_scaling.jl)
and [trace](../benchmark/trace_scaling.jl) benchmarks. When changing
member lookup or construction, replay [perturbation](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/perturbation.ipynb)
and the [coupled device](../demos/two_qubit_one_coupler_v2.ipynb)
in fresh processes. A warm benchmark can miss excessive Julia inference
on the first call.

**Dressed states and energies.** The [E5 implementation plan](quantum/perturbation_implementation.md)
covers symbolic eigenstates, held spectral sums and degenerate perturbation
theory. Start with the [two-mode example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/perturbation.ipynb).
The [review](quantum/perturbation_review.md) includes small
counterexamples for sector discovery and branch accuracy.

**Existing many-body features.** [Modes and lattices](quantum/roadmap.md#f-many-body-systems)
use a single canonical algebra for all modes of an indistinguishable
species. Particle number belongs to the state. Geometry and even the
number of sites may be left unspecified. The field theory sketches in
[phases 4–5](quantum/expression_runtime.md#delivery-order) are deferred.

**Shared coefficients.** The [coupler notebook](../demos/two_qubit_one_coupler.ipynb)
uses `collect_like_coefficients(H5)` to display a compact Hamiltonian.
Keep `H5` expanded for operations that select individual products.
See the [rewriting guide](../docs/guide/rewriting.md#group-terms-with-a-shared-coefficient).

**Joint actions.** The [QExpr update](quantum/joint_action_simplification.md)
fixes order-dependent Fock actions on independent systems. See the
[permutation example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb) and
[Fock benchmark](../benchmark/joint_fock.jl). The
[coupler transition](quantum/joint_action_simplification.md#matrix-elements-with-symbolic-coefficients)
now uses the declared actions directly. Scalar, ket, bra and operator
results share a contraction algorithm. The [benchmark comparison](quantum/simplifier_implementation.md#stage-5-verification)
records the gains and the remaining setup cost for small expressions.

**Quantum execution.** Apply the [package contract](quantum/formalisms.md#quantum-execution-contract)
to every new or overloaded method in `quantum/`. Validate rules at
declaration time. Keep ordinary calculations on expression metadata,
local algebra rules and scoped facts. Run the
[runtime benchmark](../benchmark/expression_runtime.jl) with `--require-zero`
to check symbolic operations against explicit realization controls.
Check the [joint measurement](../benchmark/joint_measurement.jl) and
[Bell reduction](../benchmark/bell_reduction.jl) benchmarks after changes
to shared contractions.

**Basis selection.** See the [quantum roadmap](quantum/roadmap.md)
and [state families](quantum/state_families.md). Gavin chose
`ket(:ψ, H)` for a general ket on a Hilbert space. With an algebra
instance as the second argument, `ket(0, Qubit; basis=:z)` and
`ket((0,), Qubit; basis=:z)` both delegate to `Qubit.z(0)`.
The [Bell declaration](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) calls this
basis `z`. The [two-basis notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb)
also uses `x`. A bare tuple on a space denotes a general indexed ket.

**State families.** The [eigenfamilies notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb)
uses `@hermitian` and `@eigenfamily` to demonstrate degeneracy.
`@family` supports labelled states with no implicit norm.
`@normalized` or `@orthonormal` supplies additional evidence.
Use `EigenFamily` to declare a spectrum for an existing composite
operator.

**Basis changes.** The [basis change notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/basis_change.ipynb)
uses target rows and source columns. `with_overlaps` returns a new
algebra instance. `overlap_matrix` preserves unknown entries, while
`basis_change` and `change_basis` require a verified full transform.

**Operator matrices.** [Ordered bases](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_matrices.ipynb)
set the output rows and input columns. For an infinite family, supply
finite labels, as in `operator_matrix(Charge.S, Charge.charge; labels=-2:2)`.
Use a tuple of ranges for independent axes and a vector of tuples for
specific combinations. The [charge cutoff](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_cutoff.ipynb)
shows why the full product must act before the cutoff.

**Explicit transformations.** The [ordered algebra notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/ordered_algebra.ipynb)
checks products and factorizations against exact matrices. Use `expand`,
`collect_coefficients`, `factor_left` and `factor_right` to choose each
operation. Use `substitute` with a scoped equation or `rewrite_once` with
a directed rule. Keep the returned relations for the next step.

**Operator functions.** The [operator functions notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb)
uses `cos`, `sin` and `exp` on a canonical operator. Use `simplify` to apply
one to a declared eigenstate. To approximate a Hamiltonian with one cosine,
select it with `target = only(find(H, cos(@...)))` and call
`power_series(H; at=target, order=4)`. This keeps powers factored until
`expand`. To inspect whole summands with their weights, use
`terms(H; proportional_to=cos(@...))`. Use `set_zero(H, target)` to remove
the selected cosine entirely.

**Exact conjugation.** The [commutator closure notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_closure.ipynb)
uses `commutator_closure(S, A)` to inspect the operator list and the
matrix for repeated commutation. Column $j$ describes the image of
operator $j$. Check `status` before using the matrix. The shared
[exponential solver](../src/quantum/algorithms/exponential_action.jl)
evaluates terminating commutator chains, rotations and squeezing. The
[recurrence search](../src/quantum/algorithms/recurrences.jl) can follow
whole sums when individual products keep growing. The
[scalar formulas](../src/quantum/algorithms/recurrence_action.jl) handle
repeated roots and selected coupled systems. A closed matrix
may still lack a supported solution. In that case `simplify` keeps the
original product. The [frame guide](../docs/guide/frames.md)
uses the exponential directly and compares conjugation with moving
the Hamiltonian into a rotating frame.

**Exact moving frames.** For $U=e^S$, use
`frame_transform(H; generator=S, time=t)` when $[S,\dot S]=0$.
The `derivative` keyword on this generator form takes $\dot S$.
The positional call `frame_transform(H, U'; derivative=dU')`
takes the derivative of the inverse unitary. Supplying both
`parameter` and `order` on the generator form selects the series,
which keeps the nested commutators for noncommuting derivatives.

**Powers.** Write `b1.a^3` for `b1.a * b1.a * b1.a`. Consecutive equal
operators display as powers. With `@variables n` from Symbolics,
`b1.a^n` holds the exponent symbolically. Use `substitute(b1.a^n, n => 3)`
to recover the ordered product.

**Whole terms.** Use `keep_only(H, b1.N, b1.a^2)` to keep the
weighted number and pair annihilation terms. Use
`set_zero(H, b1.a', b1.a; exact=true)` to drop the two linear terms
while preserving products that contain these operators. Both operations
inspect the top-level summands in written order. Expand first to select
terms within a factored polynomial.

**Exact coefficients.** Use `simplify` to expand and combine supported
scalar weights and `numerical` to approximate closed ones. Use `expand`
explicitly for operator products. With `using Symbolics: Num`,
`cos(Num(2))` keeps the exact angle. Ordinary Julia `cos(2)` has already
evaluated to a float before SQT sees it. In a displacement phase, write
`(1//2) * (...)` to keep exact inputs rational. For a transmon
transition, use `facts = Relations(positive=(EC1, EJ1))` and pass
`facts` to `expectation(ψ, H, facts)` or `simplify(gap, facts)`.
The one-argument method for a bare `Num` belongs to Symbolics. See the
[scalar design](core/exact_scalars.md) and
[coherent state example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/coherent_states.ipynb).
With positive bases, exact fractional powers and real symbolic exponents
can combine in products and quotients. The [operator functions
example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_functions.ipynb) shows the same rule
for `1//4` and `2//3`. Operator powers keep their existing semantics.

**Ordering.** In a canonical `@algebra`, declare `[a, a'] => 1` in
`@commutators` and add `@order a' a` to put creation operators first
during `simplify`. Use `simplify(expand(H))` for a factored polynomial.
The [ordering example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_ordering.ipynb) also uses
`order_operators(expr, (S, N); trace=true)` for an explicit order.

**Indexed sums.** The [identity resolution example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb)
uses `resolution(z; trace=true)` to inspect the basis and labels.
`sum(expr, index, domain)` binds a Symbolics variable and holds the sum.
`expand` materializes finite sums. `free_indices` identifies unbound labels
and `delta` represents
the Kronecker delta of two labels.
Infinite sums stay formal. An explicit finite selection of an orthonormal
family gives a projector.

**Traces and density operators.** See the [trace notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/finite_trace.ipynb)
and [design notes](quantum/traces.md). Declare a scalar value with `@trace Z = 0`
inside `@algebra`. Otherwise `tr(A)` returns a symbolic diagonal sum. `simplify`
applies algebraic identities and `expand` materializes finite sums.
Use `operator_matrix` for an explicit cutoff. `density(ψ)` builds the projector of a normalized
ket. `density(ρ)` checks an operator for positivity and unit trace.
Inspect `density_conditions(ρ)` before adding justified assumptions and
equations to the local relations.

**Subsystems.** In [the Bell example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb),
`ptrace(ρ, b)` traces out the second qubit. Use a tuple to trace out several
systems. The exposed endpoints determine the support of each reduction.
An implicit identity on a traced system contributes its dimension.

**Documentation.** The [package guide](../docs/index.md) includes symbolic
sums, operator functions, subsystem reductions, [frame changes](../docs/guide/frames.md),
[RWA](../docs/guide/rotating.md) and [SW](../docs/guide/effective.md).
The [coupler article](../docs/examples/coupler.md) uses a checked figure
with [reproduction instructions](../docs/README.md#reproduce-the-coupler-figure).
The [page inventory](../docs/pages.jl) controls the reading order. Keep
newer features in notebooks until the public API has settled. Keep the
V1 material separate.
From the repository root, `sh docs/preview.sh` builds the guide with
DocumenterVitepress and serves it on the loopback interface. The build
uses an isolated [Julia project](../docs/Project.toml) and
[npm dependencies](../docs/package.json). Keep generated HTML out of git.

**Source organization.** The [source inventory](source_inventory.md)
tracks exports, shared helpers and include order. All five stages of
the [reorganization](source_inventory.md#organization-review) are complete.
[Shared expressions](../src/quantum/expressions/qexpr.jl) and
[algebra bindings](../src/quantum/algebras/algebras.jl) load with
[core](../src/core/core.jl) and the [interface](../src/quantum/interface.jl)
alone. [Canonical mechanics](../src/quantum/formalisms/canonical/canonical.jl)
owns the default expression constructor, system tracking, independent
factor comparison and [canonical rules](../src/quantum/formalisms/canonical/algebras/rules.jl).
[Finite label selection](../src/quantum/formalisms/canonical/states/finite_labels.jl)
and [table construction](../src/quantum/formalisms/canonical/representations/tables.jl)
now serve multiple operations. Each operation decides whether a selection
must be complete. [Automatic simplification](../src/quantum/formalisms/canonical/simplification/entrypoints.jl)
and [scalar contraction](../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
run independently of explicit expansion, rewriting, ordering and sums.
[Shared display](../src/display/display.jl) loads with core alone.
[Canonical display](../src/quantum/formalisms/canonical/display/display.jl)
adds Dirac notation, diagram labels and bound sums. The [quantum roadmap](quantum/roadmap.md#d-mixed-states-and-subsystems)
tracks the trace revision and subsystem work.

**Algebra-driven simplification.** Each `QAlgebra` now prepares its
[local rules](quantum/algebra_simplification.md) at construction. The
[short notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb) uses a single
declaration in two instances and checks a ket action against `.core`.
Run `julia --project=. benchmark/joint_measurement.jl` to compare
construction, local actions, joint actions and scalar contractions.

**Joint measurements.** The [Bell state notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb)
shows how to measure one of two independent qubits. The
[short wrappers](quantum/hilbert_space_roadmap.md#short-wrappers)
use ordinary `QExpr` products for single and joint states. For example,
`squared_norm(ψ)` simplifies `ψ' * ψ`. Shared simplification and
property rules handle the mathematics.

The seven phases of the [implementation plan](implementation.md) cover
the single-system calculation. Start with the [Phase 7 notebooks](../examples/README.md#phase-7)
to try [flat quantum expressions](quantum/formalisms.md) and the
[canonical measurement calculation](quantum/hilbert_space_roadmap.md#first-calculation).
Use `generate_map` to inspect a full product and `interpret` to evaluate
a scalar path at one. Measurement retains both projected kets at their
original scale. A single-system result also records the projection law
and the Gram maps before and after simplification.

See [notebook display](core/maps/diagram_layout.md) for the distinction
between a map signature, `diagram(map)` for paths and
`structure_diagram(object)` for the structure of a map, space or point.

Gavin chose [map algebras](core/algebra/map_algebras.md) for local
composition and point rules. Maps can connect different spaces, as
in the section law. The [linear presentation](core/algebra/presentations.md)
is a separate proposal. Quantum expressions in `@algebra` select
[`QAlgebra{F}`](quantum/algebras_and_families.md#quantum-rules-on-a-fixed-system).
An `@algebra` declaration binds only its name in the caller. Access a
member as `Charge.N` or destructure explicitly in a local scope.
Declarations are [reusable by default](quantum/algebras_and_families.md#reusing-the-same-declaration).
For two transmons, start with `q1 = Charge(:q1)` and `q2 = Charge(:q2)`.
These are independent realizations. The [two-transmon notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb)
uses their existing maps, vectors and local rules to compute a coupling
entirely in core. Labelled factors keep their assignments in any insertion
order. The [quantum version](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_transmons.ipynb) uses
`*` for all products, including `q1.charge(2) * q2.charge(3)`. The
[endpoints](core/constructions/tensor_products.md#5-symbolic-endpoints)
of the ket or bra must cover every system of the operator. Multiplying
`q1.N * q2.charge(3)` raises `DimensionMismatch`. This check works without lifting maps
or completing Hilbert spaces. A many-body algebra can remain one system.
Use [`generate_map`](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generate_map.ipynb) to construct a
single core map explicitly. Joint spaces use the physical spaces as
factor keys. The [tensor unit convention](core/constructions/tensor_products.md#7-generating-one-map)
accounts for the scalar ends of kets and bras.
The [core Hilbert tensor product](implementation.md#core-hilbert-tensor-products)
remains independent of symbolic measurements.
The [macro selection rules](quantum/algebras_and_families.md#how-the-macro-chooses-the-algebra)
cover the default quantum declaration, `@algebra Charge{CanonicalQuantumMechanics}`
and the equivalent in-block `@formalism CanonicalQuantumMechanics`.
Keep the canonical default in package assembly and the vocabulary in
the selected parser. Rules over existing objects retain inference
when no selector is supplied.
The [spin-½ example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/spin_half.ipynb) shows the quantum
rules and the core map action. The [angular momentum example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/angular_momentum.ipynb)
keeps both labels free in `jm(j, m)`. One set of operators acts on
states with different $j$ in the same space. Its `@basis` declaration
uses [parameterized rules](core/algebra/map_algebras.md#rules-with-parameters)
to evaluate `@eigen` and `@action` at the labels of the input ket.
Use the [oscillator](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/harmonic_oscillator.ipynb) to check
the formal adjoint pair at the vacuum. The [charge shift](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_shift.ipynb)
uses an explicit unitarity assumption, an integer translation, and a
derived operator with an exact matrix element. The [domain notes](quantum/algebras_and_families.md#the-domain-of-the-charge-operator)
explain the additional data required to work beyond the finite span.

Keep adding short, runnable Julia notebooks to [examples/](../examples/README.md)
as each phase introduces new operations. Update the index and run the
examples against the active package.

**Coding assignments.** Use Sol agents for all coding tasks throughout
the project, including implementation, tests, bug fixes and refactoring.
The coordinating agent handles planning, task assignment and review.

The working tree already contains substantial changes outside the plan.
Leave those changes alone. The current notes describe the intended design.

The [implementation plan](implementation.md) gives Sol agents the proposed
source hierarchy, seven phases and acceptance tests.

Start with the [overview](00_overview.md), then read the
[shared interface](core/interface.md), [operator properties](core/algebra/operator_properties.md)
and [Hilbert space roadmap](quantum/hilbert_space_roadmap.md).
The [consistency review](consistency_review.md) records earlier decisions.
The [quantum formalisms note](quantum/formalisms.md) carries forward
Gavin's original idea for typed quantum expressions.

Gavin prefers short exchanges, one design decision at a time. Give a
concrete mathematical example and a recommendation. Record agreed
decisions in the relevant notes. Include labeled diagrams and equations
where they clarify a construction. Check math rendering and relative links.

## Where the conversation stopped

Gavin chose [operation maps constructed on demand](core/structures.md#constructing-operation-maps-on-demand).
He also chose [canonical property propagation](core/maps/composition_properties.md#propagation-through-a-chain).
Keep the written composition tree and use its ordered factors for the
same guarantees under reassociation.

Gavin chose context-aware `satisfies` queries for [enclosing expressions](core/relations.md#preserving-guarantees-of-enclosing-expressions).
Constructors and `hasprop` remain independent of local facts.

Gavin chose [flat quantum expressions](quantum/formalisms.md#associative-quantum-expressions)
and interpretation of the complete product. Gavin also approved
[normalizing declarations](core/interface.md#normalizing-map-declarations)
for `Unitary()` and `OrthogonalProjection()`. Store the two components
of each. Use `hasprop` for stored entries and `satisfies` for the full
classification. Gavin kept the yes/no measurement as the first milestone
and chose [ket normalization](quantum/formalisms.md#normalized-kets) as
shorthand for isometry. He chose a [symbolic adjoint](core/algebra/duals_and_adjoints.md#from-a-map-to-its-adjoint)
with explicit pairing choices when needed. Expand through Riesz only
on request.

## Decisions to preserve

- **Architecture.** Build a symbolic math engine from spaces, maps and
  composition. Algebra and geometry, including bundles, belong in the
  core. Quantum formalisms interpret those objects in a separate layer.
  A future proof engine is a goal. Current scope is explicit rules and
  local checks sufficient for quantum mechanics.
- **Identity.** No UUIDs. Bare primitive spaces agree by name. Structured
  spaces compare underlying space, structure data and declared properties.
  Independent declaration order is irrelevant. Named points compare
  name, distinguished space and declared property set. Primitive maps
  additionally compare their full [signature](core/maps/maps.md).
  Additional membership leaves the distinguished space intact.
- **Structure.** Use abstract subtyping for genuine specialization and
  tuples for independent structures. Select tuple components by query
  before dispatch. A Hilbert space is an inner product space complete
  in its induced metric. Finite dimension over the reals or complexes
  establishes this automatically.
- **Maps.** Endpoints come from the distinguished function space.
  Parentheses mean evaluation, including map-valued arguments. Use
  $g\circ f$ for composition. Identity evaluation returns its input.
  Identity composition creates a new map preserving the other operand's
  space, signature and declarations. Cartesian products flatten in order.
  A map declared by endpoints alone has one unmarked slot for its whole
  domain, including a product domain. An explicit signature groups
  factors into slots and records the field and indices
  of linear and conjugate-linear slots. Caller grouping changes none of this.
- **Construction and rewriting.** Constructors select the result space.
  [Composition](core/maps/composition_properties.md) carries only listed
  shared properties with compatible parameters. Naming $C:=AB$ preserves
  the product's guarantees. Substituting an independently declared $C$
  using a local equality returns the new expression and extended
  [Relations](core/relations.md). Never mutate $C$ or the original
  relations. Preserve membership and [domain conditions](core/domains.md).
- **Scalar backend.** Use native Symbolics.jl scalars and SymbolicUtils.jl
  rewriting. The core checks mathematical validity and keeps factor
  order. TermInterface.jl provides the [bridge](core/symbolic_integration.md).
- **Quantum layer.** Keep `QExpr{F}` parameterized only by formalism.
  Atoms use `.method = identity` and `.arguments = (value,)`. A composite
  flattens nested sums and products of the same operation in written
  order. Interpret the whole product before converting an overlap to
  a scalar. Canonical roles come from the
  distinguished spaces `Kets(H)`, `Bras(H)` and `Operators(H)`. The same
  endpoints can describe all three when $H=\mathbb C$. The tensor unit
  is $\mathbb C$. Recover a vector from its ket by evaluating at $1$.
- **Analysis.** The inner product is linear in its second slot. Bras
  use the continuous dual. [Riesz](core/algebra/duals_and_adjoints.md)
  is conjugate-linear, while precomposition $A'(\ell)=\ell\circ A$
  is linear. `Operators(H)` uses complex-linear endomorphisms on all
  of $H$. `Bounded()` and `Bounded(M)` are optional. Keep restricted
  domains explicit and guard adjoint identities accordingly.

## First milestone

The [roadmap](quantum/hilbert_space_roadmap.md#first-calculation) traces
unitary evolution followed by a measurement with projection $P$.

$$
p=\langle\psi|U^\dagger P U|\psi\rangle
=\|P U\psi(1)\|^2.
$$

The Born rule supplies the physical interpretation. The core supplies
the equalities. Check $P=0$, $P=I$, the complementary outcome $I-P$,
and global phase invariance. Use $P=I/2$ as a negative test for the
projection rewrite. These checks run in [the measurement integration tests](../test/integration/measurement.jl).

The [build order](implementation.md#build-order) separates the geometry
branch from this calculation. Mixed-formalism expressions can wait.
Subsystem reductions, dynamics and Fock spaces remain later work.
