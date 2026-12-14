# Typed calculus, states and perturbative solvers

The phase-7 checkpoint reuses the existing Taylor, differentiation, frame and SW
algorithms through a common ambient-object protocol. A typed object is not an
implicit finite representation. See the [progress checklist](../development/migration_progress.md)
for subsequent work and retained limitations.

## Fixed-object formal calculus

`exp(A)` is now a **formal** exponential of a typed endomorphism in a linear
context. Its existence does not certify analytic convergence or an unbounded
operator domain. Adjoint still requires a dagger context. The formal inverse
is `exp(-A)`, and `simplify` cancels a direct product of the two exponentials.
This does not require a dagger or a Hermiticity declaration. Negative powers
of arbitrary maps other than identities and formal exponentials remain
unsupported.

`power_series` and `differentiate` support central scalar coefficients and ordered
products on fixed typed objects, including rectangular maps and admissible tensor
products. The existing series rules and budgets apply. Zero-centered exponentials
and conjugations use the same coefficient and commutator algorithms as legacy
operators. A noncommuting nonzero constant exponent still requires a custom
Fréchet/Duhamel rule and is rejected by default. A noncommuting exponential
derivative must first be expanded to a supported polynomial.

Object/fiber identities, support labels and construction data may not vary with
the expansion/differentiation parameter. Variable fibers are rejected with guidance
to supply an explicit fixed-fiber identification or transport. This checkpoint
does not invent a connection or differentiate across unrelated contexts.

TermInterface reconstruction, substitution and formal display support these nodes.
Scalar coefficients remain visible AST operands, not hidden inside matrix atoms;
substitution retains endpoints and the existing parity guards. Scaled sums have
explicit display parentheses.

## Explicit finite reduction and states

```julia
model = finite_hilbert_model(:spin, 2)
X = finite_map(:X, model, model, [0 1; 1 0])
expand(X^2)              # retains the formal ordered product
expand(X^2; space=model) # identity in this finite realization
E12 = matrix_unit(model, 1, 2)
```

`expand(...; space=model)` requires a supported finite orthonormal realization
and matching endpoints. It evaluates the represented matrix and returns an ordinary
QExpr linear combination of canonical matrix units and scalar coefficients.
Matrix units have stable identities and compact coordinate metadata. No global
rewrite rule is installed. An abstract `RewriteStrategy` and a finite reduction
are separate choices; passing both is rejected. Expression traversal and output
term budgets are checked; they do not bound dense matrix-algebra cost.

`finite_matrix(exp(A), model)` evaluates a matrix exponential only for concrete
finite numeric entries. Symbolic exponentials must be expanded first. Fully
substituted constant scalar wrappers are unwrapped during finite evaluation.

```julia
up = ket(:up, model; amplitudes=(1,0))
Z = finite_map(:Z, model, model, [1 0; 0 -1])
expectation(Z, up; model=model) # 1
rho = density(up; model=model)
tr(rho; model=model)           # 1
```

Model-explicit inspections include `isket`, `isbra`, `isoperator`, `isscalar`,
`normalization`, `overlap` and `ishermitian`, each with `model=...`. Without that
keyword the legacy predicate/query conventions remain unchanged; an abstract
morphism does not acquire a finite certification by its printed name. Symbolic
state normalization returns `nothing` when it is not numerically established.
Normalization inspection checks the computed norm exactly; a constructor tolerance
does not install a permanent exact-unit-norm assumption.

A finite ket has one numeric amplitude per basis vector. Unit normalization is
checked by default; `normalized=false` admits unnormalized vectors and `atol`
sets an explicit numeric tolerance. Linear combinations with symbolic coefficients
are ordinary typed expressions. `density(ket; model)` constructs the outer product;
it does not renormalize the vector. `expectation` does not divide by its norm.

`density(name, model, matrix; atol=0)` checks concrete matrix Hermiticity, unit trace
and numerical positive semidefiniteness to the requested tolerance. This is a
finite numerical check, not a symbolic positivity theorem. Generic declared
operators and abstract objects gain no positivity or trace capability.

## Shared SW and frame drivers

```julia
using Symbolics: @variables
@variables λ Δ g t
blocks = BlockDecomposition(model; blocks=((1,), (2,)))
r = schrieffer_wolff(Δ*Z/2 + λ*g*X;
    parameter=λ, order=2, decomposition=blocks)
transform(X, r)
frame_transform(X, exp(-im*λ*t*Z);
    time=t, parameter=λ, order=2, space=model)
```

The finite block constructor validates a complete partition of basis positions.
The callback constructor also accepts a typed object or finite model and retains
the driver's idempotence, adjoint, identity, gauge and generator-equation checks.
`EigenoperatorSolver` uses the canonical finite units to infer scalar-gap
transitions where possible, or accepts a declared basis. HarmonicSolver with an
EigenoperatorSolver basis supports the same finite path. Custom solver callbacks
remain subject to the same independent checks and must preserve typing.

The existing SW driver and `SWResult` are reused, including denominator conditions,
order conventions and observable transforms. Finite SW verification uses exact
scalar simplification; it does not silently accept floating residuals via a new
tolerance. Exact data or symbolic parameters are preferable for these proofs.

The frame convention remains `|ψ′⟩ = U|ψ⟩`, with connection term
`+im*hbar*(∂t U)*U′`. Tests include an independent matrix oracle and the expected
third-order remainder for a second-order frame polynomial. Fixed-object formal
frames are also supported where unitarity can be proved by the existing rules.

## Finite occupations and guarded legacy specializations

`occupation_function(fock_model, callback)` evaluates the callback at each finite
occupation tuple and returns a scalar-coefficient QExpr diagonal operator.
`occupation_diagonal(expr, fock_model)` extracts its represented occupation diagonal.
These respect the actual fermionic basis or bosonic cutoff, with no infinite ladder
shift identity. They work with explicit finite block decompositions and the shared
EigenoperatorSolver, including an independently tested two-mode fermionic SW example.

Legacy canonical/eigenfamily APIs and infinite-ladder OccupationSolver and
TransitionSolver algorithms remain available on their existing declared
representations. Those solvers and transition filters explicitly reject typed
finite inputs; a cutoff matrix must not inherit an infinite ladder denominator
rule. General symbolic CAR normal ordering, mixed-statistics embeddings, arbitrary
odd graded tensors and unbounded lifts remain unsupported. Finite state/occupation
operations and solver migration do not weaken phase-6 exchange guards.

See [series and calculus](../../examples/series_and_calculus.ipynb) and [static Schrieffer–Wolff](../../examples/schrieffer_wolff.ipynb) for executable examples.
The next checkpoint is phase 8: theory records and application/extension examples.
