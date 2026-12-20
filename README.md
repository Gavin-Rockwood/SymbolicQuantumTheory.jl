# SymbolicQuantumTheory.jl

## Rebuild status

The rebuild supports symbolic spaces, structure selection, and property
declarations, along with points, map evaluation, argument signatures, and
composition. Local relations support directed rewrites and equality
substitution. Domain checks retain pending requirements for map evaluation
and guarded scalar division. SymbolicUtils rules can match and rewrite
typed expressions. Cartesian products provide ordered factors and
projections, and pullbacks express compatibility between maps with a
common target. Vector spaces and linear map spaces support field-aware
linearity, pointwise operations, and coefficient collection. Inner products,
Hilbert space checks, bounded maps, and symbolic adjoints support guarded
operator identities. The canonical quantum layer tracks kets, bras, and
operators and derives projection measurement probabilities. Scoped
algebra rules describe how maps compose and act on points. The same
`@algebra` syntax accepts quantum products, actions, and commutators.
Try the [Julia notebooks](examples/README.md) or see the
[implementation plan](plan/implementation.md).

```julia
using SymbolicQuantumTheory

X = Space(:X)
dimension = Property(:dimension, 2)
plane = Space(:X; properties=(dimension,))

@assert X == Space(:X)
@assert plane != X
@assert hasprop(plane, dimension)
```

## Legacy V1 examples

The examples below describe the API in [V1](V1/).

A Julia prototype for symbolic quantum algebra with validated input/output spaces,
explicit binary multiplication groups, Symbolics scalar coefficients, and native
SymbolicUtils rewrite rules.

```julia
using SymbolicQuantumTheory
H = HilbertSpace(:spin; dimension=2, algebra=pauli_algebra())
s = operators(H)
@assert s.sx*s.sx == identityoperator(H)       # cheap constructor rule
@assert simplify(s.sx*s.sy) == im*s.sz        # explicit simplification
ψ = ket(:ψ, H)                              # normalized, not an orthogonal basis
φ = ket(:φ, H)
z = ψ' * φ                                 # unknown complex Symbolics scalar
@assert H in scope(z)                        # operands retained, no name registry
```

State families are callable. Bind a custom family once to reuse its states,
or declare eigenvalues directly on an individual ket.

```julia
using SymbolicQuantumTheory
h = HilbertSpace(:mode; algebra=canonical_algebra())
o = operators(h)
ψ = eigenfamilies(h).number(3)
H = o.x^2 + o.p^2
energy = EigenFamily(H; name=:energy, eigenvalue=n -> 2n + 1)
@assert simplify(H * energy(2)) == 5 * energy(2)
χ = ket(:χ, h; eigenvalues=(H => 5,))
@assert simplify(H * χ) == 5χ
```

Use `@algebra` to declare generators, relations, and state families together.
For a transmon, the two directed charge translations are adjoints of each
other. Their average is the Josephson operator `jump`.

```julia
using SymbolicQuantumTheory

@algebra transmon operators=o begin
    @generators charge shift_plus shift_minus
    @adjoints begin
        charge => charge
        shift_plus => shift_minus
    end
    @invertible shift_plus shift_minus
    @commutation_rules begin
        [o.charge, o.shift_plus] => o.shift_plus
        [o.charge, o.shift_minus] => -o.shift_minus
    end
    @product_rules begin
        o.shift_plus * o.shift_minus => 1
        o.shift_minus * o.shift_plus => 1
    end
    @eigenfamily charge(n::Int) begin
        orthogonal = true
        o.charge * charge(n) => n * charge(n)
        o.shift_plus * charge(n) => charge(n + 1)
        o.shift_minus * charge(n) => charge(n - 1)
    end
    @derived begin
        jump = (o.shift_plus + o.shift_minus) / 2
    end
end

q1 = HilbertSpace(:q1; algebra=transmon)
o = operators(q1)
charge_ket = eigenfamilies(q1).charge
@assert commutator(o.charge, o.shift_plus) == o.shift_plus
@assert simplify(expand(o.jump * charge_ket(0))) == (charge_ket(1) + charge_ket(-1)) / 2
```

Each Hilbert space using `transmon` gets its own bound charge family.
The [custom algebra guide](docs/src/custom_algebras.md) explains declaration
sections and rule reuse. The [family extension guide](docs/src/family_extensions.md)
covers standalone `@eigenfamily` declarations and the `EigenFamily` constructor
for use with existing algebras. The [transmon notebook](examples/transmon_from_scratch.ipynb)
derives the Hamiltonian action and computes the low-energy spectrum.

Run the tests with `julia --project=. test/runtests.jl`.
For interactive examples, choose a topic from the [notebook index](examples/README.md).
Start an IJulia kernel in the examples directory or repository root and run that
notebook in order. Its first code cell activates the project.
Install the project dependencies with `julia --project=. -e 'using Pkg; Pkg.instantiate()'`
if they are not already available.
The checked dependency baseline is Symbolics 7.46.0, SymbolicUtils 4.51.0,
TermInterface 2.0.1; integration was tested with Julia 1.13.2.

See [semantics and API](docs/src/semantics.md), [implementation status](docs/development/implementation.md),
and [runnable examples](examples/). This prototype has no general numerical quantum-state backend,
general symbolic positivity proofs, superoperators, full continuum analysis,
or QuantumDevices migration layer.

For one continuous quantum degree of freedom, use `ContinuousSpace(:oscillator)`.
Its `operators` supply `a,adag,n,x,p`; `rewrite(expr; basis=:ladder)` or
`rewrite(expr; basis=:quadrature)` substitutes the declared operator-basis definitions. Call `expand` separately
when algebraic reduction is wanted. Number, generalized position/momentum, and coherent
states are demonstrated in [the continuous-space example](examples/algebra_and_states.ipynb).

Shared source and tests are organized by purpose: `algebra/`, `spaces/`,
`qexpression/`, `states/`, `indices/`, `operations/`, `series/`, and `perturbation/`.
Concrete operator and state definitions live together under `src/families/`.
See the [project guide](docs/development/project_guide.md) for file ownership and
the [family extension guide](docs/src/family_extensions.md) for adding a family.

Types use capitalized names (`QExpr`, `Algebra`, `HilbertSpace`); factories use
lowercase names (`operator`, `ket`, `density`, `pauli_algebra`). Both `ket` methods
share one internal construction path. Specialized state factories are
`fock_state`, `position_state`, `momentum_state`, and `coherent_state`.
`density` is an ordinary operator with assumptions.

Quantum expressions now display as mathematical text in the terminal and LaTeX
in compatible notebooks. Use `display(expr)` or `Latexify.latexify(expr)`; see
[mathematical display](docs/src/display.md). Product grouping remains explicit.

Analytic tools include commutators, local `power_series` expansions, and static
`schrieffer_wolff` block diagonalization built on general exponential conjugation.
Block maps and generator solvers are extensible; `transform(A,result)` applies the
same generator to drives and observables. See the [SW guide](docs/src/schrieffer_wolff.md)
for examples, denominator conditions and supported scope.

For nonlinear oscillators, `occupation_function` supplies ordered functions of
the number operator, and `OccupationSolver` solves SW equations with
occupation-dependent transition gaps. The notebook includes a driven Kerr
oscillator, its harmonic limit, transformed drive, and resonance checks.

Occupation functions and solvers accept tuples of modes, including cross-Kerr
energies and exchange transitions. `frame_transform` adds the time-dependent
unitary connection term, and `schrieffer_wolff(...; time=t)` supports analytic
harmonic generator solving with scalar or occupation-dependent gaps via
`HarmonicSolver`. The notebook includes both separate and combined examples.

`transition_blocks` selects retained occupation/spin transitions and drive
harmonics, allowing resonant exchange to remain while other couplings are
eliminated. `TransitionSolver` handles mixed Pauli/occupation-dependent gaps.
See the [QuantumDevices analysis roadmap](docs/development/quantumdevices_analysis.md)
for the connection to its transmon–resonator and tunable-coupler dev tutorials.

An initial categorical kernel now supports typed objects and morphisms, abstract
algebra presentations, explicit rewrite strategies, and checked finite matrix
representations without creating Hilbert spaces. See [typed maps and abstract
algebras](docs/src/typed_algebras.md) and the [runnable example](examples/typed_maps_and_geometry.ipynb).
Existing quantum-space APIs retain their behavior; the geometric backend migration
is not yet implemented.

See [geometric models](docs/src/geometric_models.md) for finite weighted sections and the spin/oscillator model bridge.

[Composite model guide](docs/src/composite_models.md) · [Migration progress](docs/development/migration_progress.md)

[Finite Fock models and exchange](docs/src/fock_models.md) describes the phase-6 checkpoint.

[Typed calculus and solvers](docs/src/typed_calculus.md) describes the supported phase-7 checkpoint.

Theory records, finite algebraic states, lattice systems, declared smeared fields,
explicit frame transport, locality and polynomial/module adapters are demonstrated
in the [theory extension guide](docs/src/theory_extensions.md).
See the [future capabilities roadmap](docs/development/future_roadmap.md) for
unsupported features and their prerequisites; phase 9 of the migration remains.

Use `rewrite` or `substitute` for a single replacement pass, `simplify` for local
identities and scalar cleanup, and `expand` for ordered polynomial expansion and
collection. These contracts apply to both quantum-space and typed-map expressions.
