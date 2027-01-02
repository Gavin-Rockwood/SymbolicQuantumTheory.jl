# Quantum mechanics after joint measurements

**Planning status.** The package already supports declared algebras,
state families, multiple bases, symbolic products on independent systems, generated
maps and pure-state measurements. See the [implementation checklist](../implementation.md)
for completed work. Milestone A covers [how to select a basis and declare eigenstates](state_families.md).
Milestone B adds [finite coordinate changes](state_families.md#finite-change-of-basis)
and [operator matrices](state_families.md#operator-matrices-and-projections).
Milestone C adds [explicit transformations, operator ordering and indexed sums](#c-symbolic-transformations).
[D1 and D2](traces.md) add algebraic traces, density operators and subsystem
reductions. D3 adds mixed-state statistics. The first
[Hamiltonian transformations](hamiltonian_transformations.md) cover
exact changes of frame, supplied generators and static Schrieffer–Wolff
calculations on operator algebras and complete finite bases.

The [exact coefficient plan](../core/exact_scalars.md) follows the
operator functions work. It covers local and joint states, explicit
coefficient collection and numerical evaluation without choosing a basis.

## Delivery order

The current priority is [time evolution for repeated pulse calculations](time_evolution_implementation.md).
Start with finite gates, then periodic reductions and alternative propagators.

The [canonical simplifier review](simplifier_rebuild.md) motivates a
[six-stage implementation plan](simplifier_implementation.md).
The shared scheduler now handles both review examples in one call.
[Stage 3](simplifier_implementation.md#stage-3-implementation)
reduces independent factors before expanding their combinations.
[Stage 4](simplifier_implementation.md#stage-4-implementation)
checks the premises of each local action and shares contraction with
trace calculations. [Stage 5](simplifier_implementation.md#stage-5-verification)
removed the superseded walkers and verified the public API, notebook
examples and cost of the shared algorithm.

The next many-body feature is [fusion states](many_body.md#a-representation-on-fusion-states).
The [core presentation design](../core/algebra/presentations.md#a-group-its-operators-and-their-linear-combinations)
separates a group word from its images in different representations.
Occupation models and braid representations share the indexed relation machinery.
Defer phases 4–5 of the [expression migration](expression_runtime.md#delivery-order)
until the approach to field theory has been reconsidered. Many-body
statistics can be implemented within canonical mechanics.

Start with two bases of one qubit. Use their matrix representations as
independent checks throughout the later milestones. The dependency column
lists the prerequisites for the first useful result in each row.

| Milestone | First useful result | Depends on |
| --- | --- | --- |
| A. State families | `ket(0, Qubit; basis=:z)` and `Qubit.z(0)` give the same bound ket, distinct from `Qubit.x(0)` | Existing prepared algebras |
| B. Finite representations | Convert between bases and produce a matrix with explicit row and column conventions | A and finite enumeration |
| C. Symbolic transformations | Expand an ordered product, collect coefficients and explain a chosen rewrite | Existing relations and flat expressions. Basis sums additionally need A |
| D. Mixed states | Trace out either qubit of a Bell pair and recover the maximally mixed state | A–B, linearity and finite sums from C |
| E. Dynamics | Construct and verify time evolution of a two-level system | B–C. Density evolution also needs D |
| F. Many-body systems | Distinguish two fermion modes from two independent qubits | A–C and parity rules. Sector realization uses direct sums. Indexed relations work on ordinary Hilbert spaces. |
| G. Core mathematics | Supply the structures needed by each branch, including a separate geometry track | See the dependency table below |

The suggested sequence is A through F. Work on C can start alongside
B. Mixed states, pure-state dynamics and finite occupation models can
then progress independently. Build finite examples first so explicit
Hilbert completion never blocks a symbolic product of independent systems.

## A. State families

Follow the [detailed design and migration](state_families.md). Deliver
these in small, independently tested changes.

- [x] **A1. General and basis kets.** Keep `ket(:ψ, H)` general for
  a Hilbert space `H`. Add the forwarding overload on a `QAlgebra`
  instance. Preserve each family's structural identity through realization.
  Update tests that currently equate a bare tuple to a family member.
- [x] **A2. Two bases.** Permit multiple `@basis` declarations. Match
  actions and overlaps by family as well as by operator and system.
  In the [Bell notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) name the
  computational basis `z`.
  Show `ket(0, Qubit; basis=:z) == Qubit.z(0)` and use `q1` and `q2`
  for the actual joint state. This example rename does not reserve `z`
  or silently alias `state` on other algebras.
- [x] **A3. General and spectral families.** Separate label validity,
  nonzero vectors, orthonormality, closed span and eigenvalue laws.
  Allow a family to describe a composite Hamiltonian. Test degeneracy,
  unknown overlaps and dependent labels with general angular momentum.

The [two-basis notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb) shows a
generic ket, two distinct states labelled zero, one operator acting
differently on each, and an unknown cross overlap. It checks the same
action with `generate_map` and `.core`.
The [eigenfamilies notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb)
compares two eigenstates with the same energy to a pair with different
energies, then fixes one overlap in a local calculation.

## B. Finite representations

- [x] **B1. Overlaps.** Declare one direction of a cross-basis overlap
  law, infer its conjugate and check consistency against independently
  known actions.
  Add explicit coordinate conversion with the [target-row convention](state_families.md#finite-change-of-basis).
- [x] **B2. Matrices.** Obtain matrix elements from existing scalar
  products. Require ordered input and output lists. Compare addition,
  composition and adjoints with exact small matrices on complete
  orthonormal bases. Check that both operator matrices intertwine with
  the basis change from B1. For independent systems give a factor order at
  export time. Swapping it must give the corresponding permutation.
- [x] **B3. Restrictions and cutoffs.** Distinguish an exact representation
  from a finite projection. For a charge shift verify that truncating
  after each multiplication changes the top state. Select states with
  `labels` or separate `rows` and `cols`. Return an ordinary Julia matrix.

The [basis change notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/basis_change.ipynb) checks a
complex basis change and a round trip. The [operator matrices notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_matrices.ipynb)
uses ordered tensor factors. The [charge cutoff notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_cutoff.ipynb)
checks the zero-offset charge model from the [V1 example](../../V1/examples/transmon_from_scratch.ipynb)
against a tridiagonal matrix. The numerical ground-state residual
measures accuracy within the five-state model. It cannot estimate
the error from omitting higher charges.

## C. Symbolic transformations

### Shared scalar coefficients

- [x] [`collect_like_coefficients(expr)`](../../docs/guide/rewriting.md#group-terms-with-a-shared-coefficient)
  groups top-level products with the same numeric or symbolic weight up to
  sign. For example, `g*X + g*X' - g*P - g*P'` becomes `g*(X + X' - P - P')`.
  [`collect_coefficients`](../../src/quantum/formalisms/canonical/transformations/coefficients.jl)
  combines weights on the same product, as in `g*A + h*A → (g+h)*A`.
- [x] [`expand(expr; group_coefficients=true)`](../../src/quantum/formalisms/canonical/transformations/expansion.jl)
  groups after distribution. Default expansion is unchanged. On an already
  expanded Hamiltonian, use the standalone function to avoid another
  expansion pass. The [coupler demo](../../demos/two_qubit_one_coupler.ipynb)
  displays nine groups for the 16 products of `H5`. All 16 coefficients
  and the nine matrix-element estimates of frequencies, anharmonicities
  and couplings agreed exactly. On Julia 1.13.2 with `-O2`, the median of
  21 warm calls to `collect_like_coefficients(H5)` was 0.69 ms with
  946,496 bytes allocated. Calling `expand(H5; group_coefficients=true)`
  on that same expanded input took 0.98 ms and allocated 1,156,800 bytes.
- [x] [Regression tests](../../test/quantum/canonical/transformations.jl)
  cover interleaved groups, signs, symbolic fractions, exact weights,
  typed zeros and noncommuting factor order. [Matrix tests](../../test/quantum/canonical/operator_matrices.jl)
  cover mixed subsystem support. The [runtime check](../../benchmark/expression_runtime.jl)
  verifies that grouping a coupling uses no formal maps.

### Analytic recipes

- [x] [Reusable procedures](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/procedures.ipynb) return an
  effective Hamiltonian and an independent replacement history on each call.
  Pass algebra instances after the Hamiltonian to reuse the same steps
  with different input systems. Retrieve locally created oscillators
  through `history.algebras`.
  The [coupler recipe](analytic_recipes.md) names all nine oscillator
  parameters with `parameterize` and restores their circuit expressions.
- [x] [Save a procedure](analytic_recipes.md#save-the-recipe-for-another-julia-session)
  as an inspectable expression tree or [readable YAML](../../test/fixtures/procedures/transmon_procedure.yaml).
  Load it with explicit bindings in a fresh Julia session. Check the
  declaration before calling any registered functions.
- [x] Add [procedure control flow](procedure_control_flow.md) for local
  substitution dictionaries, repeated steps and conditional stages.
  Replay finite loops and branches from readable YAML without `eval`.
- [ ] Use the resulting definitions across SW and subsystem projection,
  then compile them for repeated scalar evaluation.

### Existing transformations

- [x] **C1. Explicit transformations.** Extend existing
  [substitution and rewriting](../core/relations.md) to bound quantum
  expressions. Distribute products on request. Collect equal ordered
  terms and factor a common left or right factor only on that side.
  Add an anticommutator using ordinary products. Preserve scopes,
  typed zeros, noncommuting order and pending domain conditions.
- [x] **C2. Directed ordering.** Let the caller supply an ordering of
  generators. Orient exchanges with their commutator or anticommutator
  corrections. Detect cycles, cap expansion and expose unresolved terms.
  Keep `simplify` predictable. A declaration of equality supplies no
  preferred expansion direction. An optional derivation records the
  matched subexpression, rule, premises and result at each step.
- [x] **C3. Sums and identity resolutions.** Introduce bound indices,
  capture-free substitution, renaming and finite iteration over dependent
  label domains. Require completeness and orthonormality for a full
  resolution of the identity. A partial orthonormal sum yields a
  projector. Hold infinite sums formally until convergence and any
  exchanges of limits are justified.

The [ordered algebra notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/ordered_algebra.ipynb)
expands $(A+B)^2$ into four ordered terms, factors $AB+AC$ on the left
and compares both routes with matrices. The [examples in the README](../../README.md#ordered-algebra)
also demonstrate a single directed rewrite and a local substitution.

| C1 operation | Effect |
| --- | --- |
| `expand(expr; max_terms=4096)` | Distribute products in written order. Check the term limit before forming the expanded product. |
| `collect_coefficients(expr)` | Combine repeated terms while keeping $AB$ distinct from $BA$ on the same system. |
| `keep_only(expr, A, B)` | Keep summands proportional to either target, with their original coefficients and order. |
| `set_zero(expr, A; exact=true)` | Drop summands proportional to $A$. Keep $AB$ and $BA$. |
| `set_zero(expr, A)` | Replace occurrences of $A$ with zero, including factors inside products. |
| `factor_left(expr)`, `factor_right(expr)` | Extract a common prefix or suffix without moving operators through each other. |
| `anticommutator(A, B)` | Form $AB+BA$ using ordinary products and addition. |
| `substitute(expr, from => to)` | Replace every matching occurrence in a canonical expression and return the new expression. |
| `substitute(expr, replacements)` | Apply a dictionary of quantum and scalar replacements simultaneously, then check the resulting endpoints. |
| `substitute(expr, from, to, scope)` | Use an equation in scope once, in the requested direction. Return the expression and updated scope. |
| `rewrite_once(expr, rule, scope)` | Apply one directed rule if its premises hold. Return the expression and scope. |

An equation can transfer facts into the returned scope. For example,
if `U` and `V` are unitary and `U * V = C` is assumed locally,
substitution into `C' * U * V * ψ` gives `C' * C * ψ`. The new scope
lets `simplify` recover `ψ`. The original scope and the declaration
of `C` stay unchanged. The [transformation tests](../../test/quantum/canonical/transformations.jl)
check both scopes and the corresponding directed rule.

### Choosing an operator order

`order_operators(expr, (A, B))` requests `A` before `B`. The
[ordering driver](../../src/quantum/formalisms/canonical/transformations/ordering.jl) visits inverted adjacent
pairs. Operators absent from the order act as barriers. It uses the
[exchange laws](../../src/quantum/formalisms/canonical/transformations/exchanges.jl) available in the current
algebra and local `Relations`. Generators on independent systems commute.
For a single system, the correction depends on the law and its orientation.

| Evidence | Replacement for $BA$ |
| --- | --- |
| $[B,A]=C$ | $AB+C$ |
| $[A,B]=C$ | $AB-C$ |
| $\{A,B\}=C$ | $-AB+C$ |
| No admissible law | Keep $BA$ |

Declare a commutator in `@commutators` or an anticommutator in `@products`.
A local `RewriteRule` for either bracket can require premises. An equation
alone gives no direction. An optional [`@order` declaration](algebras_and_families.md#choosing-a-default-operator-order)
selects the direction for `simplify` on that algebra. Each instance
uses its own order for adjacent operators on the same system. Use
`simplify(expand(H))` to distribute a factored polynomial before ordering.
`order_operators(H; trace=true)` exposes the exchanges made using the
declared orders. Pass a tuple to `order_operators` for a different order
on a single call.

The [charge example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_ordering.ipynb) checks
$N^2S=SN^2+2SN+S$ using the full products before choosing matrix labels.
With `trace=true`, `.steps` records each matched `pair`, the `rule`,
its `premises` and the intermediate `result`. Inspect `.expression` for
the collected answer and `.unresolved` for remaining inversions and
their reasons. Repeated words along a derivation can signal a cycle.
The default limits are 1,000 exchanges and 4,096 terms.

### Indexed sums and resolutions

The [identity resolution notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb)
inserts `resolution(z)` between two qubit operators and checks the result
by comparing matrices. With `trace=true` the result records the expression,
family, ordered labels and the evidence for interpreting the sum.

| Call | Kind | Meaning |
| --- | --- | --- |
| `resolution(z)` | `:identity` | Sum over a complete finite orthonormal basis. |
| `resolution(charge; labels=-1:1)` | `:projector` | Explicit selection of three orthonormal states. Even a selection covering every label retains this classification. |
| `resolution(charge)` | `:formal` | Held sum over all integer charges, with no labels enumerated. |

For a general summand, `sum(jm(j, m), (j, m), (0:1, j -> -j:j))`
visits the allowed values of `m` for each `j` when expanded.
The callback form remains available when the summand needs a function.
Use a side-effect-free callback. Notebook display and type inference
for an empty sum can call it with symbolic indices.
`rename_index` changes a displayed index. `substitute` replaces free
scalar variables without capturing them. `expand` and `resolution`
limit finite sums to 4,096 terms by default. Infinite or undetermined
sums remain formal. No convergence or exchange of limits is inferred.

The [source organization review](../source_inventory.md#organization-review)
documents the shared label selection and table helpers available for finite traces.

## D. Mixed states and subsystems

- [x] **D1. Finite trace and density operators.** Begin with an
  endomorphism on explicit finite support. Prove the trace is independent
  of the chosen orthonormal basis. Treat `ψ * ψ'` as a projector for a
  normalized ket. Accept a density operator with evidence of positivity
  and trace one. Preserve pending conditions for unknown weights. An
  arbitrary positive operator can have a different trace.
- [x] **D1 revision.** Follow the [trace API and migration plan](traces.md).
  Prepare `@trace` declarations at algebra construction. Make `tr(A)`,
  `density(ρ)` and `density_conditions(ρ)` independent of basis selection.
  Hold diagonal sums symbolically unless an exact trace declaration applies.
  Use `simplify` for [index contractions](traces.md#symbolic-sums-and-free-indices)
  and `expand` to enumerate a finite sum.
- [x] **D2. Partial trace.** Use [`ptrace(ρ, b)`](traces.md#subsystem-reduction)
  to contract only the specified physical systems.
  For a product dyad, tracing system `b` gives

  $$
  \operatorname{Tr}_b\!\left(
  |u\rangle\langle v|\otimes|s\rangle\langle t|\right)
  = \langle t\mid s\rangle\, |u\rangle\langle v|.
  $$

  Extend linearly, including every cross term. Track the full system
  support explicitly when an operator omits factors. An implicit
  identity contributes the dimension of a traced spectator. Check
  factor-order independence, tracing no systems, tracing all systems
  and an invalid key. Compare local and reduced expectations.
- [x] **D3. Statistics.** Compute purity and finite von Neumann entropy
  using the eigenvalues of a positive normalized operator. Specify the
  logarithm base and take the zero contribution by continuity. Compare
  a coherent Bell state with the incoherent mixture of its components.
- [ ] **D4. Measurements and channels.** Model effects, finite POVMs,
  Kraus maps and instruments. Check positivity and completeness, sum
  outcome probabilities to one and verify trace preservation for the
  channel. Require an instrument for state updates. Keep an unnormalized
  outcome when its probability is zero and guard division when unknown.
  Reproduce the existing two-outcome projective measurement.

**Notebooks.** [Traces and density operators](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/finite_trace.ipynb)
covers D1. [Reducing a Bell pair](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb)
checks both marginals against $I/2$, verifies trace one and compares a local
expectation with its reduced value. [Mixed-state statistics](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/mixed_state_statistics.ipynb)
checks global purity one, marginal purity $1/2$ and marginal entropy
one bit. The planned `qubit_channel.ipynb`
will demonstrate dephasing and two instruments with
the same outcome probabilities but different conditional states.

### What a finite trace establishes

For a finite orthonormal list $E=(e_i)$ let $P_E=\sum_i |e_i\rangle
\langle e_i|$. The diagonal sum $\sum_i\langle e_i|A|e_i\rangle$
computes the trace of the compression to this span. Each term uses
the whole operator $A$. For a product $AB$, inserting $P_E$ between
the factors can change the answer.

Two orthonormal bases of the same finite span are related by a unitary
matrix $U$. Write $f_j=\sum_i e_i U_{ij}$. Then

$$
\sum_j\langle f_j|A|f_j\rangle
=\sum_{i,k}\langle e_i|A|e_k\rangle
  \sum_j \overline{U_{ij}}U_{kj}
=\sum_i\langle e_i|A|e_i\rangle.
$$

For $A=|u\rangle\langle v|$ this sum equals $\langle v|P_E|u\rangle$.
A complete basis gives $\langle v|u\rangle$. For compatible maps
between finite spaces, summing over both complete bases gives
$\operatorname{tr}(AB)=\sum_{ij}A_{ij}B_{ji}=\operatorname{tr}(BA)$.
This cyclic identity need not hold for a selected diagonal of the
full product. A cutoff on an infinite basis establishes neither
trace-class membership nor the normalization of the ambient operator.

For a normalized ket, $\rho=|\psi\rangle\langle\psi|$ is self-adjoint,
$\rho^2=\rho$, and $\langle v|\rho|v\rangle=|\langle\psi|v\rangle|^2$.
Convex combinations preserve positivity and unit trace. A nonnegative
weight alone supplies no evidence that the weights sum to one.

## E. Dynamics

The [frame and generator conventions](hamiltonian_transformations.md)
apply to both E3 and E4. The [algebraic Schrieffer–Wolff plan](algebraic_schrieffer_wolff.md)
shares the frame expansion across both milestones. The following parts
can already be used independently.

- [x] Apply a numeric function to a finite Hermitian operator with an
  explicit complete basis and reconstruct the operator as a `QExpr`.
- [x] Change frames with an explicit derivative and expand a similarity
  transformation in nested commutators.
- [x] Expand a supplied generator by parameter degree, including its
  time derivative and the noncommuting connection.
- [x] Solve static Schrieffer–Wolff through fourth order using either
  operator commutators or a complete finite eigenbasis of $H_0$. Both
  paths share the expansion and verify the residual at each degree.
  Retain sectors by conserved charges or finite block IDs.

- [x] **Commutator closure.** Inspect [closed operator families](commutator_closure.md#public-inspection)
  with `commutator_closure(S, A)`. Simplify commuting and single-gap
  exponential pairs and evaluate symbolic frame changes without basis enumeration.
- [x] **Terminating chains and rotations.** Evaluate finite commutator
  series, Pauli rotations and exchange between two modes with the
  [exact exponential action](commutator_closure.md#4-solve-only-supported-systems).
- [x] **Recurrences and limits.** Search for exact dependence among
  successive commutators and solve supported repeated and distinct roots.
  Keep unresolved assumptions and exhausted searches symbolic.
- [x] **Commuting moving generators.** Compute the [derivative correction](commutator_closure.md#where-the-generator-derivative-enters)
  exactly when the generator commutes with its derivative.
- [ ] **Operator differentiation.** Revisit exact noncommuting derivatives
  when symbolic differentiation of `QExpr` can represent them.
- [ ] **E1. Constant finite Hamiltonian.** Introduce operator functions
  on a supported spectral decomposition or finite matrix. Check the
  projectors, degeneracies and their resolution of the identity.
  For self-adjoint $H$, real time and positive $\hbar$, construct
  $U(t)=\exp(-\mathrm{i}tH/\hbar)$. Verify the initial condition,
  unitarity, composition in time and norm conservation.
- [ ] **E2. Calculus.** Give parameterized maps fixed source and target
  spaces. Define ordered product, adjoint and sum rules for real-time
  derivatives. Keep the derivative of a noncommuting exponential
  unevaluated until a justified formula applies. Compare Schrödinger
  ket evolution and Heisenberg observable evolution, including explicit
  time dependence. Check density evolution after D.
- [ ] **E3. Drives and pictures.** Use a two-time propagator with
  $U(t,t)=I$ and $U(t,s)U(s,r)=U(t,r)$. Test the order of two
  noncommuting pulses. Provide a
  time-ordered expansion and a change of frame with its derivative
  term. For differentiable unitary $W(t)$ and
  $|\phi\rangle=W^\dagger|\psi\rangle$ the transformed
  Hamiltonian is $W^\dagger H W-\mathrm{i}\hbar W^\dagger\dot W$.
- [x] **E3. Rotating frames.** Rotate an operator with a finite
  harmonic expansion exactly, then apply an explicit RWA cutoff.
- [x] **E4. Perturbation.** Solve for harmonic drives and static
  occupation-dependent gaps at selected single-mode levels following the
  [acceptance checks](algebraic_schrieffer_wolff.md#delivery-and-acceptance).
- [x] **E5. [Degenerate perturbation theory](perturbation.md).**
  Start with [symbolic eigenstates](perturbation.md#start-with-an-unspecified-eigenstate),
  indexed energies and held spectral sums. Resolve dressed states and
  energies for a free oscillator label and the resonant Duffing pair
  whose splitting first appears at second order. See the
  [implementation and checks](perturbation_implementation.md).

**Notebooks.** `qubit_evolution.ipynb` uses $H=\hbar\omega X/2$ and
checks $P(1)=\sin^2(\omega t/2)$ from the initial `z(0)`.
[Changing Hamiltonian frames](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/hamiltonian_frames.ipynb)
evaluates a rotating frame at a specified time.
[Generator frames](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generator_frames.ipynb) compares
the Hamiltonian and observable in a time-dependent rotation.
[Algebraic exchange](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebraic_exchange.ipynb) removes
a detuned exchange using oscillator commutators. [Retained exchange](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/retained_exchange.ipynb)
keeps the same transition by conserving total occupation.
[Dispersive coupling of two qubits](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_pair.ipynb)
checks the effective Hamiltonian and a transformed observable against
direct conjugation. [Rotating frame and RWA](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/rotating_frame_rwa.ipynb)
shows the counter-rotating terms. [Driven SW](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/driven_sw.ipynb)
checks exact resonance and [Kerr shifts](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_kerr.ipynb)
checks virtual levels beyond the requested occupations.

## F. Many-body systems

Use one algebra for a collection of indistinguishable particles.
`f = FermionModes(:f)` and `b = BosonModes(:b)` leave the site count
unspecified. Either constructor also accepts a site count or a lattice
as its second argument. A symbolic count `L` contributes the bound
`1:L` to inferred sums. A creation or annihilation operator changes
particle number within the same algebra.

Write occupations as pairs. In `f.fock(i => 1)` every other site is
empty. In `b.fock(i => 1, j => 2; default=5)` every other site has
occupation five. For an unspecified site set, a nonzero default
describes a formal background with no assumed finite particle total.

The set of sites can also remain unspecified. Indexed operators then
obey the same commutator or anticommutator rules as those on a finite
lattice. Keep a Kronecker delta when equality of site labels is unknown.
Use increasing site order for the parity sign in a concrete occupation
ket. Independent algebra instances still commute. Put every fermionic
mode that must anticommute in the same algebra.

The lattice describes sites and undirected bonds. The Hamiltonian
chooses hopping coefficients and interactions on those bonds. A
chain and a ring on the same sites can use the same operators and
occupation states. A matrix calculation needs a finite label selection
whenever the basis is open-ended.

With `@variables i j`, the held sum `H = sum(f.c[i]' * f.c[j], (i, j))`
binds both indices. It includes every ordered pair and the diagonal.
`expand(H)` enumerates the pairs only when the sites are known and
finite. To restrict the Hamiltonian to hopping between neighbors, sum
both hopping directions over the undirected pairs in `bonds(L)`.

- [x] **F1. Modes.** The [mode tests](../../test/quantum/canonical/many_body.jl)
  check the vacuum, Pauli exclusion, exchange signs, exact bosonic
  ladder coefficients, number eigenvalues and symbolic site sums.
  They verify $\{c_i,c_j^\dagger\}=\delta_{ij}I$ and $\{c_i,c_j\}=0$
  for every pair of sites on the full two-mode fermion basis.
- [x] **F2a. [Indexed algebras](many_body.md#general-indexed-operators).**
  The [indexed relation tests](../../test/quantum/canonical/indexed_relations.jl)
  cover local spin commutators, conditional replacements and the braid
  relation on three strands. The [spin example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_spins.ipynb)
  resolves a symbolic delta with a local equation.
- [x] **F2b. [Index domains](many_body.md#index-domains-and-held-sums).**
  The [hopping sum](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/indexed_sums.ipynb) binds site and spin
  separately. A symbolic size can be specialized before expansion.
  A named unspecified set stays formal.
- [x] **F2c. [Occupation models](many_body.md#multiparticle-wrapper).**
  The [shared constructor](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiparticle.ipynb) separates
  exchange between sites from the occupation ladder at a site. The
  [local commutator](../../test/quantum/canonical/mode_exchange.jl)
  includes the top-occupation projector at a finite cap.
- [x] **F2d. [Sectors](many_body.md#occupation-representations-and-sectors).**
  The [matrix tests](../../test/quantum/canonical/sector_matrices.jl)
  distinguish fixed-total selections, total cutoffs and local caps.
  The [particle queries](../../test/quantum/canonical/particles.jl)
  inspect states, operators and held sums on one mode system.
  Realize the usual exact boson and fermion representations via the
  symmetric and antisymmetric powers in G.
- [x] **F2e. [Braid words](many_body.md#abstract-braid-relations).**
  The [braid example](../../docs/examples/braid-words.md) compares two
  representations of the same generators and tests the local relations.
- [ ] **F2f. [Fusion states](many_body.md#a-representation-on-fusion-states).**
  Check the action of the generators on the two channels of three
  Fibonacci anyons.
- [ ] **F2g. [Lattice geometry](many_body.md#lattice-geometry-comes-later).**
  Defer spatial embeddings and paths until the algebra examples are
  established. Keep existing sites and bonds available independently.
- [ ] **F3. Ordering and Wick expansion.** Reuse C's transformations with
  statistics-aware signs. Specify the reference vacuum or Gaussian state
  and its contractions. Check a four-operator expectation against direct
  action. Leave unsupported states unevaluated. Extend to full Fock space
  after the Hilbert direct sum and domain work in G.

[Two fermion modes](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_fermion_modes.ipynb) compares
creation orders and the matrices for all pairs and nearest neighbors.
[Boson hopping](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/boson_hopping.ipynb) follows one hop
on a three-site chain. The [teaching sequence](many_body.md#teaching-sequence)
continues with projection, Abelian exchange and Fibonacci braids using
the current API. The [V1 occupation examples](../../V1/examples/occupation_and_multimode.ipynb)
track changes of individual mode occupations. An exchange can change
both of those occupations while preserving the total in F2d.

## G. Mathematical infrastructure

Keep these constructions in core. Quantum code selects their roles and
supplies physical assumptions. The rows describe when each is needed.

| Branch | First consumer | Acceptance check |
| --- | --- | --- |
| Finite spans, inclusions, projections and direct sums | E4, F2 | A projection onto a proper span is idempotent. Compose direct sum inclusions and projections to recover the identity or typed zero. |
| Finite trace and positive endomorphisms | D1 | Trace of a rank-one map agrees with the reversed overlap. Check compatible cyclic products and basis invariance. |
| [Hilbert tensors](../core/constructions/tensor_products.md#4-inner-products-and-completion) | Explicit joint Hilbert maps | Construct the induced pairing and completion with its inclusion. Check the scalar unit, adjoints and bounded unitary extensions. Keep unproved bounds open. |
| Finite spectral calculus and parameterized maps | E1–E3 | Reconstruct a degenerate Hamiltonian from its spectral projectors. Differentiate a product in the original order. |
| Dense domains, closures, self-adjointness and spectral measures | Unbounded observables and infinite-dimensional dynamics | Check equality of domains for self-adjointness. A formal charge action on a span supplies no automatic bounded extension. |
| Trace-class operators and convergence | Infinite-dimensional mixed states | Require summability and legitimate interchanges. The identity on an infinite-dimensional space cannot be a normalized density operator. |
| Hilbert direct sums and permutation actions | F2–F3 | Recover the vacuum sector, verify the symmetry projections and distinguish finite-particle vectors from their completion. |
| [Bundles](../core/geometry/fiber_bundles.md), [sections](../core/geometry/sections.md) and [vector bundles](../core/geometry/vector_bundles.md) | Independent after core phases 4–5 | Prove the section law, test the Möbius seam and add sections over the same base point. Then study parameter-dependent state spaces. |

For each branch, start with the smallest example in its acceptance
column. Add a short notebook when that construction becomes usable.
Keep general proof search, mixed formalisms and an abstract algebra
presentation separate from this sequence.

## Delivery and review

1. Assign coding and test work to Sol agents. Follow the existing
   [verification procedure](../implementation.md#how-to-verify-a-phase).
   Land one checked behavior at a time. Mark a milestone complete only
   when its examples run and the negative cases preserve unknown facts.
2. Each milestone supplies a positive example, a counterexample and a
   comparison with core maps or an independently specified finite matrix.
   Run the full suite, check method ambiguities, run new notebooks in
   fresh kernels and inspect centered math. Update the notebook index.
3. Retain the [joint measurement](../../benchmark/joint_measurement.jl)
   and [Bell reduction](../../benchmark/bell_reduction.jl) benchmarks.
   Measure instance construction separately from repeated execution.
   Cover two bases, repeated overlap tables and partial traces.
   Track allocations, rule budgets,
   term counts and cross-instance isolation.
4. End with a coupled-device calculation. Build two charge Hamiltonians
   on explicit finite cutoffs, add a coupling, compare symbolic and
   matrix elements, evolve a state and trace out one device. Change the
   cutoff to expose boundary effects. Compare with a perturbative model
   in a regime where the assumed denominators are separated from zero.
   This exercises A–E. F adds an oscillator or multimode realization.
