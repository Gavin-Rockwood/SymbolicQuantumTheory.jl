# Typed maps and abstract algebras

This is the implemented phase 0–2 kernel of the categorical backend plan.
`MapObject` is an abstract object, not an `AbstractSpace` or a hidden Hilbert space.
Its arrows are ordinary `QExpr` values with a `MorphismSignature` containing their
domain and codomain. The object's immutable `MapContext` carries the typing context
and its explicitly declared capabilities. Existing quantum expressions retain
`Signature` and their original space-based behavior.

## Objects, arrows, and capabilities

```julia
using SymbolicQuantumTheory
C = MapContext(:maps; linear=true, dagger=true, monoidal=true)
A, B, D = (MapObject(C,n) for n in (:A,:B,:D))
f = morphism(:f,A,B)
g = morphism(:g,B,D)
compose(g,f)                 # f first, then g; also written g*f
identitymap(A)
expand(g*(f+f))          # bilinearity, with products kept in order
adjoint(g*f)                # adjoint(f)*adjoint(g)
tensor(f,g)                 # ordered tensor product, not implicit composition
```

`MapContext` defaults to no extra capabilities. Without `linear=true`, addition,
scalar multiplication (even by 0 or 1), and zero maps are rejected. Without
`dagger=true`, taking an adjoint is rejected. Without `monoidal=true`, tensor
construction is rejected. These are declarations of the kernel's supported law
sets, not automatic proofs of a supplied analytic model. A context with none of
these options can still describe abstract, potentially nonlinear maps, identities
and composition; it does not numerically apply a nonlinear function.

Linear contexts use the existing central Symbolics/real/complex scalar system.
Parallel-arrow addition requires exactly matching endpoints and context, including
when one operand is zero. Compositions require `domain(left)==codomain(right)`.
Independent declarations with the same names are different objects/arrows. Different
contexts cannot mix implicitly. `ismorphism` identifies this typing path; legacy
`isket`, `isbra`, `isoperator` and `isscalar` remain space-signature predicates.

`tensorunit(C)` and `tensor` use a strict ordered convention: nested tensors flatten,
and tensoring with the unit gives the same object. Repeating an object in two tensor
slots preserves both occurrences. Identity maps and componentwise composition obey
tensor functoriality; linear tensors distribute over sums. No braiding, swap,
categorical duality, general trace, or interchange of arbitrary endomorphisms is
inferred from the monoidal flag. Those capabilities are later migration phases.

`scope` on a typed morphism reports its endpoint and intermediate abstract objects;
these are not ambient Hilbert-space supports. Ordinary construction preserves binary
composition grouping; `expand` may use associativity. Display and TermInterface
reconstruction work on the same QExpr representation. Substitution validates arrow
endpoints/context and keeps central scalar replacements scalar.

## Presentations and strategies

```julia
F = AlgebraPresentation(:canonical; generators=(:X,:P), dagger=true,
                        selfadjoint=(:X,:P))
X, P = values(algebra_generators(F))
I = identitymap(F.object)
ccr = AlgebraRelation(X*P-P*X,im*I; label=:CCR)
Q = with_relations(F,(ccr,))
strategy = RewriteStrategy(Q,RelationRewrite(ccr; leading=P*X))
expand(P*X; strategy)    # X*P - im*I
expand(P*X)              # P*X: no relation is selected implicitly
```

The initial presentation API supports one abstract carrier object, finite named
generators and central scalar coefficients. General multi-object arrows work in the
map kernel; a multi-object algebra-presentation/representation API is not implemented.
`AlgebraRelation` validates parallel linear sides. `with_relations` makes a fresh
immutable presentation sharing the original carrier and generator declarations.
This deliberate refinement permits comparing strategies on the same terms; it does
not install relations on the carrier globally. Strategies and representation maps
record the exact presentation they use.

The equations are separate from their orientations. `RelationRewrite` solves one
defining equation for an explicitly chosen nonempty word with a known nonzero numeric
coefficient. The leading word must have unit coefficient in its supplied expression;
its coefficient in the equation can be any supported known nonzero number. This
avoids silently dividing by a symbolic quantity assumed nonzero. Symbolic right-hand
coefficients, such as a central hbar, remain supported. Adjoint relations may be
oriented explicitly; the engine does not automatically complete an ideal or compute
all consequences of a star presentation.

`expand` distributes, collects scalar coefficients and rewrites contiguous
ordered words. It never swaps atoms solely because their names/supports differ.
Strategies use defining-relation provenance, and their caches are call-local.
A cycle or exhausted `max_steps`, `max_terms`, or `max_depth` budget raises an error.
Termination/confluence for arbitrary presentations is not promised, and a failed
reduction is not proof of inequivalence. Structural `==` stays structural.

Existing native SymbolicUtils callbacks can be explicitly adapted:

```julia
using SymbolicUtils: @rule
callback = @rule (~a * ~b) => (~a == X && ~b == P ? P : nothing)
trusted = RewriteStrategy(F,TrustedRewrite(callback; provenance=:user_assumption))
expand(X*P; strategy=trusted)
```

This intentionally demonstrates a trusted user assumption, not a consequence of
CCR. In `expand`, trusted callbacks are tried on expanded complete words after
matching relation rules, not used as an automatic subword matching engine.
In `simplify`, they are tried on existing expression nodes, so they can match a
whole sum or function without first expanding it. Results must be
parallel expressions built from declared generators. They cannot silently introduce
foreign contexts or undeclared atoms. Identity expressions are valid callback inputs.
A trusted callback can make false mathematical assertions; validation checks typing,
scope and budgets, not a theorem. Callbacks must be pure and retain immutable behavior across calls;
mutable captured state is not validated by the framework. Normalizations or
homomorphism checks using it
inherit that trust. It does not mutate the presentation's equations.

## Finite representations and their composition

`MatrixRepresentation(presentation, images; dimension=nothing, atol=0, rtol=0)`
checks every defining relation and self-adjoint generator declaration. Images form
a named tuple with exactly the declared generator names, and square numeric matrices
of a common positive dimension. The default checks are exact. Explicit tolerances
request approximate entrywise checks; they are not proofs of exact relations.
Matrices are copied into immutable storage, and `represent(expr, representation)`
returns fresh matrix storage. Symbolic matrix validation and general analytic
operator representations are not part of this milestone.

The [typed maps and geometry notebook](../../examples/typed_maps_and_geometry.ipynb) constructs all nine Pauli
products and verifies them against independent 2×2 matrices. No Hilbert object is
fabricated to declare the algebra. Matrix realization is an explicitly chosen
finite representation, not a package-wide numerical quantum backend.

`AlgebraHomomorphism(source,target,images; strategy=nothing)` maps source generators
to expressions in the target. The supplied strategy must belong to the target.
Construction verifies source relations and self-adjoint declarations by reduction
in the target; unproved checks raise errors. It preserves unit, central scalars,
composition and the involution when the source declares it. Targets of dagger
sources must also declare dagger structure.

`represent(expr, homomorphism)` evaluates this substitution. `compose(g,f)` composes
two compatible algebra homomorphisms, and `compose(matrix_representation,f)` composes
a target matrix representation with a homomorphism. Both reconstruct and revalidate
the resulting map, including its source relations.

A representation can be nonfaithful: sending a free generator to zero does not
make it zero in the source algebra. Matrix-specific and target-specific identities
never get installed on the original expressions. A star-capable target is checked
only against the explicitly selected presentation and assumptions.

## Current boundaries

This milestone provides the typed kernel, strict ordered tensor/linear/dagger laws,
abstract associative presentations, explicit scoped strategies, finite matrix
representations, and checked homomorphism composition. It preserves existing
Hilbert-space calculations. The [geometry bridge](geometric_models.md) adds model-backed single-space
constructors and checked operator realizations. The implementation does not
introduce braiding/fermionic contexts, solve unbounded-domain problems, perform
arbitrary categorical proofs, or implement general functors.

The [typed calculus checkpoint](typed_calculus.md) now supports fixed-object formal
exponentials, series, derivatives and provable frames. Finite states, traces and
SW require explicit finite realization data; no analytic trace or positivity is
inferred from a context alone. `expand` and commutator operations
retain the ordered abstract path unless a finite model is explicitly supplied.
`simplify` uses local identities and scalar cleanup without general polynomial
expansion or implicit finite realization. It accepts a scoped `strategy`, just
as `expand` does. For generic X and Y, `simplify((X+Y)^2)` keeps the square,
while `expand((X+Y)^2)` distributes the four ordered products.
Identity maps and formal exponentials of linear endomorphisms are invertible.
For the latter, `inv(exp(A)) == exp(-A)` and `simplify` cancels the direct
product in either order. Negative powers of arbitrary typed maps still raise
an error. No general invertibility or positivity is inferred.
