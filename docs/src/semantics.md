# Semantics and API

## Spaces and expression identity

`HilbertSpace(:H; dimension=nothing, algebra=Algebra())` creates a fresh
primitive identity, even for the same printed name and dimension. `operator(:A,H)`
and `ket(:ψ,H)` are also fresh declarations. `operators(H)` and `ket(family,labels...)`
are reproducible structural members. Labels are data, not independent spaces.

`Bundle(:b, base; dimension, algebra)` describes Hilbert fibers over `PointBase()`,
`DiscreteBase(sites)`, or `ContinuousBase(:x)`. `fiber(bundle,site)` is reproducible.
Independent bundle declarations remain distinct. `SectionSpace(bundle)`,
`FockSpace(oneparticle; statistics=:boson)`, and `SectorSpace(parent,label)` have
structural identities. Only bosonic Fock algebras are implemented; other statistics
use a generic algebra. These are Hilbert-space constructions, not configuration
bundles or a geometric quantization engine.

`TensorSpace((H,K))` is optional notation. Signatures expand its explicit factors,
canonicalize unordered storage, and reject duplicates. Nested tensors flatten as
space descriptions. Fock, section, and sector spaces stay whole boundary factors.
Operators on a lattice/field/Fock space act on that full space; `modeoperators(H,i)`
keeps the mode label distinct from space identity. Partial trace accepts explicit
boundary factors, never an undeclared mode decomposition.

All quantum expressions are one immutable `QExpr` type, outside `Number`, with
atomic `QAtomic` payloads. Boundaries/children use tuples. User-supplied labels and
family constraint functions should be immutable/pure. Julia cannot prevent a user
from placing mutable data inside an `Any` payload; mutating label data after
construction is unsupported. `==`, `isequal`, and `hash` are Boolean structural
operations, including for symbolic labels; scalar algebraic equivalence can be
checked separately with Symbolics.

## Grouped composition

`signature(A)` is `Signature(outputs,inputs)`. Multiplication contracts the
intersection of left-operand inputs and right-operand outputs. Surviving duplicate
outputs or inputs are rejected. Operators acting on kets must have all inputs
supplied; bras acting on operators must consume all outputs. Partial bra-ket
contractions are valid. Disjoint kets create tensor states automatically.

Products are binary and never flattened or generically reassociated. `A*B*C`
folds left. Parentheses can determine validity:

```julia
A = operator(:A; inputs=y, outputs=z)
B = operator(:B; inputs=x, outputs=y)
C = operator(:C; inputs=w, outputs=y)
(A*B)*C                  # valid, outputs z,y; inputs x,w
A*(B*C)                  # error: duplicate surviving y output
```

`IDENTITY` is a polymorphic global identity. `identityoperator(H)` is typed.
All identities display as $\mathbb{I}$ without a space label; their signatures
still retain the input and output spaces. In a composite display context,
non-identity operators carry space labels and disjoint identity factors are
omitted. `QuantumDisplay(expr; space=..., explicit=...)` can provide a full
space or show the stored tensor factors; it never changes the expression's
signature or mathematical domain. See [display](display.md).
`c*A` collects scalar factors; `A+c` means `A+c*I` only for endomorphisms.
Zero addition is compatible with every expression. Cancellation preserves a typed
zero; composition still validates known boundaries. Sums flatten and collect equal
terms in deterministic order. Product grouping remains intact.

Adjoint swaps boundaries, conjugates coefficients, reverses products, and handles
builtin generator pairs. `transpose` deliberately raises an error. Complete
overlaps are scalar `QExpr`s with the empty legacy boundary; construction keeps
both ordered state operands and conjugation reverses them. `simplify` distributes
overlap sums and uses declared normalization. Use `collapse_scalars` to lower
the remaining contractions to native scalars. Scope is read from the surviving expression, including scalar
payloads; it is not historical provenance after annihilation by zero.

## Rules and builtin algebras

`QAlgebraRules(; constructor_rules=(), simplify_rules=())` holds native rules.
`Algebra(; rules)` attaches defaults to a Hilbert space.
All algebras share this representation. `pauli_algebra()`, `boson_algebra()`,
`canonical_algebra()`, and `angular_momentum_algebra()` are factories returning
`Algebra` objects. `Algebra()` declares no generators or extra rules.

The [custom algebra guide](custom_algebras.md) describes the declarative `@algebra` interface.
At the constructor level, custom algebras can declare `generators`, involutive `adjoints`, and
`invertible_generators`. Unspecified generator adjoints remain formal. An optional
`product_rule(a,b)` callback is installed as a native simplify rule, guarded to
receive only declared generators on the same owning space. It returns a
replacement or `nothing`; replacements undergo the usual signature validation.
`family_factory(space,name)` and `representation(generator,target)` supply
optional eigenfamily and representation-conversion behavior. The optional
`generator_notation(name,latex)` callback supplies a label and whether it already
has a superscript. State families can dispatch custom action and expectation
through `EigenFamily` hooks. See the [family extension guide](family_extensions.md)
for the complete pattern. Cheap construction
normalizes zeros, identities, coefficients, repeated terms, known contractions,
and Pauli squares; default constructor rules run for newly constructed composites.
`simplify` runs builtin and applicable default simplify rules explicitly.

```julia
using SymbolicUtils: @rule
r = @rule (~a * ~b) => (isequal(~a,A) && isequal(~b,B) ? C : nothing)
ext = extended_algebra([H1,H2], QAlgebraRules(simplify_rules=[r]))
y = simplify(expr; extended_algebra=ext)  # or a vector of extensions
```

An extension activates only when **all** required spaces occur in the input tree.
Extra input spaces are allowed. That scope is frozen for the whole simplify call.
No rules mutate a global algebra. Rules are trusted and should be oriented;
cycle detection and configurable `max_passes`, `max_steps`, and `max_depth`
limits guard nontermination, not consistency or confluence. Every
replacement must preserve signature. Scalar zero promotes to a typed zero;
nonzero scalar replacements promote to a typed identity for endomorphisms only.

SU4.51 walkers ignore custom trees, so a small TermInterface walker visits quantum
children and reconstructs through validated constructors. Coefficient trees stay
opaque during quantum rewriting. Native regular `@rule` uses ordered matching for
our nonnumeric QExpr; a narrow `vartype` compatibility method is required by this
version. Do not use `@acrule` for noncommutative products. Atom and composite TI
round trips are supported. Signature-changing rewrite results raise errors.

`pauli_algebra` supplies `sx,sy,sz`. `boson_algebra` supplies `a,adag,n` and labelled
modes; normal ordering uses counting/continuous deltas. `angular_momentum_algebra`
supplies `J2,Jz,Jplus,Jminus`. Generic operators with those names acquire no special
rules. Disjoint full-space operators commute into deterministic binary order during
simplification. Overlapping generic operators do not commute automatically.
The builtin rules are a useful oriented subset, not a complete noncommutative
polynomial normal-form solver.

## Substitution, simplification, and expansion

Use `find` to locate a subexpression before passing it to `substitute` or
`at=`. For example, `find(H, cos)` returns cosine calls anywhere in `H`,
including inside scalar coefficients. A function argument selects that exact
call head. Use `@...` to match one subtree in a more specific pattern.

```julia
find(H, cos(@...))
find(H, cos(X * @...))            # X is the existing left operand
find(H, @pattern(cos(x * ~~rest))) # a sequence in a scalar product
target = only(find(H, cos))
power_series(H; at=target, order=4)
```

Wildcard calls support binary `+`, `*`, `^`, and `tensor`, and unary
`sin`, `cos`, `exp`, and `adjoint`. Each occurrence of `@...` matches
independently. Operator products keep their recorded order and grouping:
`X * Y * @...` matches `(X*Y)*Z`, while `X * (Y * @...)` matches
`X*(Y*Z)`. When the wildcard precedes an infix operator, write
`find(H, @...() * X)` or `find(H, (@...) * X)` so Julia treats it as
a zero-argument macro. For a matched scalar multiple `c*X`,
`TermInterface.arguments(term)` returns `(c, X)`.
Use `@pattern` for other recorded call heads, named slots
(`~name`), or argument sequences (`~~rest`). Search visits the
root first and returns each structurally distinct matching node at its
first occurrence. An ordinary target uses exact equality via `isequal`.
An existing `SymbolicUtils.@rule` can serve as a matcher. Its result signals a match
whenever it differs from `nothing`.

Use `terms(H; proportional_to=N)` when you want complete additive terms
with operator body `N`. For example, it returns `[α*N]` from
`α*N + β*N^2 + γ*A + δ*I`. Supply an unscaled, nonzero target. For a
product or grouped sum, use `terms(expand(H); proportional_to=N)` if
you want to distribute it first.

`coefficient(term)` returns the scalar prefactor of one stored term.
For example, `coefficient(α*N)` gives `α` and `coefficient(A*N)` gives
`1` when both factors are operators. To select coefficients from a sum,
use `coefficient.(terms(H; proportional_to=N))`.

`set_zero(H, a^2, (a')^2)` replaces those exact subexpressions with zero.
`set_zero(H, a, a'; order=2)` selects direct integer powers of either base
at exponent two or above. A bare target counts as order one. Use `expand`
first if the powers need to be exposed by normal ordering. `set_zero` keeps
smaller, negative, and fractional powers in cutoff mode and rebuilds the
surrounding expression through its usual constructors.

| Operation | Contract |
| --- | --- |
| `substitute` / `rewrite` | One replacement pass and constructor replay; no extra algebraic reduction |
| `simplify` | Apply local identities and simplify scalar coefficients to a fixed point |
| `expand` | Distribute operator polynomials, reassociate ordered products, apply selected product rules, and collect terms |

This distinction applies to both legacy quantum spaces and typed morphisms.
`simplify((A+B)^2)` leaves the power intact for generic operators; `expand`
produces the four ordered terms. A simplification rule may introduce a sum, and
scalar multiples of sums may distribute, but `simplify` does not generally
expand products or powers of operator sums. Neither operation promises the
shortest expression, arbitrary normal ordering, or a unique result for arbitrary
user rules. `expand` performs algebraic reduction as well as distribution.

Typed `simplify(expr; strategy=...)` uses a context-local `RewriteStrategy`.
Relation rules match complete existing monomials; trusted callbacks can match
whole nodes, including sums and functions. It does not search for subwords
across an expanded polynomial. Default structural identities include functorial
tensor composition, but no matrix relation is inferred. To reduce in an explicit
finite realization, use `expand(expr; space=model)`.

Both simplifiers accept `max_passes=100`, `max_steps=100000`, and `max_depth=256`.
`normalform` has been removed entirely; update old calls to `expand`. If you also
import a scalar package's `expand`, qualify this operation as
`SymbolicQuantumTheory.expand(expr)`.

## Ordered expansion and commutators

`expand(H; at=target)` expands every structurally equal occurrence of a
quantum subexpression. For example, `expand(C*(A+B)^2; at=(A+B)^2)` expands
the square and leaves the outer product undistributed. Any `space` or rewrite
options apply to the target. A selected result must preserve its signature.
An absent target leaves the expression unchanged.

`expand(A; space=nothing, extended_algebra=(), max_steps=100000,
max_terms=10000, max_depth=256)` explicitly expands an endomorphism polynomial or
its action on a ket or bra, associates its
ordered products, applies adjacent-product algebra rules, and collects scalar
coefficients. It returns a `QExpr`; temporary polynomial storage is internal.
Repeated factors return as powers. Ordinary expression construction, display,
and structural equality retain their existing grouping behavior.

SymbolicQuantumTheory re-exports `Symbolics.simplify` and adds a method for
`QExpr`. For a scalar `c`, options such as `simplify_fractions=true` and
`expand=true` use Symbolics' scalar behavior. For a quantum expression,
`simplify_fractions=false` skips fraction normalization and the quotient
cancellation rules in its coefficients. Use `expand(H)` for ordered operator
expansion.

On a quantum sum, `simplify(a*X + a*Y)` can pull out the same scalar or
operator on the left, giving `a*(X + Y)`. It also pulls a shared operator on
the right, so `simplify(X*A + Y*A)` gives `(X + Y)*A`. It checks the stored
product edges of every summand and preserves their order. The factoring
step leaves other product groupings intact and considers the entire
sum at once. To inspect
individual monomials with `terms`, pass `expand(H)` if `H` is factored.

Coefficient simplification preserves a symbolic rational power such as
`(2x/y)^(1//4)` by skipping the fraction pass that would distribute its
exponent and approximate `2^(1//4)`. A direct Symbolics call can request the
same behavior with `Symbolics.simplify(expr; simplify_fractions=false)`.
Create the symbolic power before evaluating any numeric subexpressions.
If Julia or Symbolics has already produced a floating-point value, the
package keeps that value. Equivalent radical forms may remain separate
when a rewrite would require assumptions about signs or branches.
Exact positive numeric squares can move outside a root without a sign
assumption on its symbolic factors. For example, the radical rules rewrite
`sqrt(8x*y)` to `2sqrt(2x*y)`. They recognize perfect-square coefficients
and use a bounded search for smaller square factors.

For a quantum expression, use `simplify(H; positive=(E_C,E_J))` to declare strict positivity for
one call. For example, these assumptions allow
`E_J*sqrt(2E_C/E_J)` to become `sqrt(2E_C*E_J)`. Without assumptions, the
simplifier leaves unknown signs alone. `positive=:all` explicitly assumes
positivity for the atomic real scalar symbols in the coefficients. It
does not make assumptions about operators, state labels, or function values.
Same-base powers in a scalar quotient cancel by subtracting their exponents
where the denominator is nonzero. For example, `simplify(x^(2m+1)/x^m)`
gives `x^(m+1)` without a positivity assumption.
If the numerator is a sum, the simplifier separates its terms when that
exposes a cancellation with the denominator.

For a standalone scalar or an extracted coefficient, pass the same rules explicitly with
`simplify(c; rewriter=radical_rules(positive=(E_C,E_J)), simplify_fractions=false)`.

```julia
expand((A*B)*C - A*(B*C))             # typed zero
expand((A+B)^2)                       # A^2 + A*B + B*A + B^2, in canonical term order
commutator(A, B)                          # expand(A*B - B*A)
anticommutator(A, B)                      # expand(A*B + B*A)
nested_commutator(X, A, 2)                # [X, [X, A]]
```

Commutators require endomorphisms and infer the ambient space from
the union of operand supports. `space` can supply a larger space and must contain
those supports. Unlike `QuantumDisplay`, this actually embeds the result with
identities on missing factors. Zero and identity results retain the full ambient
signature. Even depth zero of `nested_commutator` normalizes and embeds `A` in
the common space. No transformed state is stored or required. Expansion of a
bra or ket preserves its signature, so an explicit `space` must match its
support.

For a known state action, `simplify` can apply a power one step at a time
without distributing a polynomial. For example, both `simplify` and `expand`
give $\sqrt{2}|2\rangle$ for $(a^\dagger)^2|0\rangle$ with unit-normalized
oscillator number states. The inverse factor $1/\sqrt{2}$ normalizes the result
back to $|2\rangle$.

Independent-space factors commute; overlapping generic operators do not. The
normalizer uses the algebra's existing oriented product rules, including inside
longer products and positive integer powers. Custom rules are scoped using the
original expression dependencies and the supplied ambient space. Each replacement
must preserve the pair's signature. This does not establish a complete or confluent
rewrite system for arbitrary custom algebras. Rules matching entire sums or
functions remain the responsibility of `simplify`; this operation applies product
rules to adjacent pairs. Negative powers, matrix functions, and ket-bra
contractions are opaque factors. Expanding inside these objects is not implied.

Repeated-word rewrite cycles raise an error identifying the word. `max_steps`
bounds product expansion and rule attempts; `max_terms` bounds the number of
monomials in intermediate polynomials. `max_depth` bounds recursive rewrite chains,
including rules that grow a word indefinitely without repeating it.
Exceeding a limit raises an error rather
than returning a partial result. Coefficients use Symbolics and its declared
scalar assumptions, including conjugation of real or complex variables.

### Transformation conventions

The series, similarity examples, and frame transformations use these conventions. `[A,B]=AB-BA`, and `ad_X^0(A)=A`,
`ad_X^(n+1)(A)=[X,ad_X^n(A)]`. A similarity transformation means
`exp(X)*A*exp(-X)` without assuming that `X` is anti-Hermitian. It is unitary
when `X'=-X`.

The frame convention is `ψ′=Uψ`. For energy-valued Hamiltonians,
`H′=U*H*U′ + im*ℏ*dot(U)*U′`, where `U′` in this formula denotes the adjoint.
Equivalently the derivative term is `-im*ℏ*U*dot(U′)`. The coefficient is one
for angular-frequency Hamiltonians and `1/(2π)` for Hamiltonians in frequency
units `E/h`. For `U=exp(im*ω*t*n)`, the energy-valued derivative contribution is
`-ℏ*ω*n`. This state relation only defines the convention; it introduces no state
storage. Transformation and retained-space reduction are separate operations.

Algebraic expansion distributes sums while retaining repeated factors as powers.
Commutator `depth` counts nestings, whereas perturbative `order` counts
degree in declared bookkeeping parameters. A depth cutoff is an order cutoff
only under appropriate positive-order assumptions on the generator. With a
general order-zero generator, additional treatment is required.

## States and eigenfamilies

Both `ket(name, space)` and `ket(family, labels...)` use one internal construction
boundary for their signature and normalization metadata. Named declarations have
fresh identities; family members have structural identities. `bra` accepts either
form and takes the corresponding ket's adjoint. Family constraints are checked by
the family-based method before shared construction.

Primitive kets are normalized by default. Use `normalized=false` for unspecified
norm, including generalized states. Distinct declarations have unknown overlap,
not automatic orthogonality. Tensor norms derive from factor norms; scaled-state
norms include conjugate coefficients. Outer products contract with states and
outer products without a generic reassociation rule.

See [family declarations](family_extensions.md) for callable families,
operator-based construction, named defaults, and individual eigenstates.
`F(labels...)` is equivalent to `ket(F, labels...)`. Named defaults from
`eigenfamilies(H)` share identity by space and registered name.

`EigenFamily(H,:name; observables, eigenvalues, validator, normalized=true,
orthogonal=false)` declares a joint family. Eigenvalues are functions of labels;
`validator(labels)` checks their joint domain. `ket(family,labels...; degeneracy)`
is structural. Families carry display-only `StateNotation` metadata; the default
for a custom family puts its name outside the ket as a subscript. Pass
`notation=StateNotation(qualifier=:E, roman=false)` to customize it, or
`notation=StateNotation()` to omit the qualifier. See [display](display.md).
General families are not assumed orthogonal. Set `orthogonal=true`
only when declaring that convention. Constraint functions must throw on invalid
concrete labels or return false. Symbolic constraints remain embodied by the family
and are rechecked by `substitute` after labels change.

`eigenfamily(H,:angular_momentum)` belongs to `angular_momentum_algebra`. It uses the
standard normalized orthogonal basis, exact integer/half-integer `j`, and
`m=-j:1:j`. `angular_momentum_algebra(orbital=true, fixed_j=...)` restricts labels.
Eigenvalues are `hbar^2*j*(j+1)` and `hbar*m`; standard ladder coefficients and
endpoints are supported. Ladder rules require the normalized family convention.
Eigenvalue action also propagates through sums, products, integer powers, and
formal exponentials of declared joint observables. It makes no statement that
arbitrary operators share eigenvectors.

## Formal accumulation and substitution

`Index(:i,CountingMeasure(1:3))` creates an independent bound-index identity;
`indexvalue(i)` is its Symbolics scalar. Same printed index names are independent.
`delta(i,j)` is unresolved unless discrete arguments are equal or concretely
unequal. For continuous numeric or symbolic real labels, the Dirac delta
stores their scalar difference and keeps its measure. Equal labels give the
formal `δ(0)`, which is neither zero nor a finite norm. Distinct labels do
not turn a continuous overlap into a discrete zero.
See [symbolic scalar functions](symbolic_functions.md) for the public
`DiracDelta` and `KroneckerDelta` constructors and their calculus contracts.

`bound_sum(i,body)` and `bound_integral(x,body)` stay unevaluated.
`expand_finite` explicitly expands counting sums. `substitute(expr,Dict(...))`
rechecks eigenstate constraints and avoids capture by renaming binders, including
indices inside generator labels and scalar-valued sums. Complex accumulations
are represented through their real and imaginary components. Integrals remain
formal; no distributions-at-coincidence evaluation or continuum convergence is
claimed.

## Trace, density, and formal functions

`tr` accepts endomorphisms and returns a scalar quantum trace. Explicit
reduction traces outer products to overlaps and uses known identity dimensions.
`partialtrace(A,[H])`
requires explicit factors, reduces simple tensor projectors/identities, and retains
a formal validated node when no reduction is available.

See [scalar quantum expressions](scalar_expressions.md) for collapse,
tensor-unit scalars, and explicitly declared completeness.

`operator(:ρ,H; hermitian=true, positive=true, unittrace=true)` records assumptions,
not a numerical certificate. `density(:ρ,H)` is a convenience factory for an
ordinary operator with these three assumptions enabled; there is no distinct
density expression kind. Positive operators imply Hermiticity. A false flag means
that the property is unasserted, not that its negation is asserted. Hermiticity,
positivity and unit trace require equal input and output spaces. `assumptions(ψ*ψ')` derives positivity/Hermiticity and
unit trace when its norm is known.

Repeated adjacent operator factors collect into integer powers (`A*A == A^2`,
`A^2*A^3 == A^5`). Algebra constructor rules take precedence; simplification
also applies square-product rules to powers. `A^0` is typed;
negative powers of a generic operator require `operator(...; invertible=true)`
or known Pauli/identity invertibility. The formal exponential of an endomorphism
has `inv(exp(A)) == exp(-A)` and negative integer powers `exp(A)^n == exp(n*A)`.
`simplify` cancels a direct product of opposite exponentials in either order.
`exp(A)` also supports adjoints and eigenstate action, and reduces `exp(0)` to
identity. Its adjoint is its inverse when the exponent is anti-Hermitian, but
no such assumption is needed for a formal inverse. These rules do not split
`exp(A+B)`, merge arbitrary exponential factors, expand a series implicitly,
or establish analytic domain results for unbounded operators.

## A continuous quantum degree of freedom

`ContinuousSpace(:oscillator)` declares a fresh space with `canonical_algebra()`.
It represents one quantum degree of freedom, independently of `ContinuousBase`,
which labels a bundle's spatial base. `operators(H)` returns structural atomic
`a, adag, n, x, p` on this same space. Independent spaces compose through the usual
tensor signatures. `FockSpace` uses the same `boson_algebra()` factory.

Conventions are dimensionless: `[a,adag]=I`, `[x,p]=im*I`,
`x=(a+adag)/sqrt(2)`, `p=(a-adag)/(im*sqrt(2))`, and
`n=adag*a=(x^2+p^2-I)/2`. The five generators remain atomic during ordinary
simplification. Use `rewrite(expr; basis=:ladder)` to replace `x,p,n`, or
`rewrite(expr; basis=:quadrature)` to replace `a,adag,n`.
For standalone oscillator and continuous configuration families, explicit
`rewrite(expr; transformation=change)`, and local chart actions, see
[coordinate and oscillator transformations](coordinate_transformations.md).
Here **basis means operator basis**: the chosen generators used to express an
operator. It is not a Hilbert-space basis, a matrix representation, or a unitary
change of frame. These redundant generator sets are not claimed to be linear
bases of the entire operator algebra.

Custom algebras can declare additional target names with
`Algebra(; basis_targets=(:my_basis,), representation=callback, ...)`.
`rewrite` calls that algebra's converter for the original generators that it
owns. A declared target may leave individual generators unchanged, and in a
mixed expression generators on unsupported or unselected spaces are untouched.
An unrecognized custom target is an error. `:ladder` and `:quadrature` remain
valid requests even when nothing converts; legacy callbacks without a target
declaration still receive those two names. An explicit `space` may recognize
its own target even when no generators from that space appear. Without a
selection, a generator-free expression has no authority for a custom target.

```julia
rewrite(o.n; basis=:quadrature)         # (x²+p²-I)/2, as declared
rewrite(o.n; basis=:ladder)             # adag*a
rewrite((o.x+o.p)^2; basis=:ladder)      # substitutes inside the square
rewrite(expr; basis=:quadrature, space=oscillator)
expand(rewrite(o.x*o.p-o.p*o.x; basis=:ladder)) # im*I
```

`rewrite` and `substitute` perform one replacement pass. A whole-node match wins
over matches in its children. Its replacement is returned immediately, without
traversing the inserted expression. Otherwise, original arguments are visited
and the operation is rerun on the updated arguments. Only implicit constructor
rules apply: for example, identical summands may combine and repeated factors
may become powers. There is no additional simplification, distribution,
normalization, or common-factor extraction.

Consequently, `rewrite(o.n; basis=:quadrature)` keeps the `1/2` because it belongs
to the declared replacement `(x^2+p^2-I)/2`, not because a factoring pass found it.
A rewritten power of a sum stays a power of a sum. Use `expand(result)` or
`simplify(result)` explicitly when an algebraic reduction is wanted; such a
reduction uses the ordinary algebra rules and can reintroduce number generators.
`rewrite` has no `expand` keyword. Radical coefficients remain exact.

Dictionary substitution is simultaneous: `substitute(A+B, Dict(A=>B, B=>C))`
returns `B+C`, and a replacement created by rebuilding a parent is not matched
again. Bound indices retain capture avoidance; family constraints and typed
morphism endpoints are still checked during reconstruction.

`space` selects one quantum space by identity for basis conversion, without
embedding the expression or applying normalization to other factors. Omitting
it converts all supported generators. Generic operators with matching names,
labeled generators without conversion rules, and other unsupported generators
remain unchanged. Arbitrary finite maps do not acquire a canonical
ladder/quadrature basis automatically.

`to_ladder(expr; expand=false)` and `to_quadrature(expr; expand=false)` remain
legacy compatibility wrappers. Their default uses the same one-pass conversion;
their historical `expand=true` option explicitly distributes the converted
expression. This extra option is not part of `rewrite` or `substitute`.

`eigenfamily(H,:number/:position/:momentum/:coherent)` supplies structural families,
with convenience constructors `fock_state(H,n)`, `position_state(H,q)`,
`momentum_state(H,k)`, and `coherent_state(H,alpha)`. Number labels are finite
nonnegative integers; quadrature labels are finite real numbers; coherent labels
are finite complex numbers (including real numbers). Symbolic labels retain these
constraints, which substitution rechecks. Concrete number ladders handle the
vacuum before forming a lowered state. Symbolic lowering remains formal when
positivity is unknown; substituting zero and simplifying correctly annihilates it.

`normalization_convention(family_or_state)` distinguishes `UnitNorm()`,
`UnspecifiedNorm()`, and `DeltaNormalized(measure)`. `normalization(state)` retains
the existing unit-norm predicate. General `EigenFamily` declarations also accept
`normalization_convention` and an `overlap_hook(a,b)` returning a scalar or `nothing`.
Number states have counting-delta overlaps; position/momentum states have formal
continuous deltas, including at coincidence. They reject `normalized=true` and
never acquire finite unit-norm expectations. Normalization, orthogonality, and
completeness are independent; no completeness identity is installed.

Coherent states are unit normalized and nonorthogonal, with overlap
`exp(-conj(alpha)*alpha/2-conj(beta)*beta/2+conj(alpha)*beta)`.
Number/coherent overlaps use
`exp(-conj(alpha)*alpha/2)*alpha^n/sqrt(factorial(n))`; the reverse is conjugated.
Other cross-family overlaps remain formal. Only `a` has coherent ket eigenaction;
its adjoint gives the bra relation with `adag`. Elementary coherent expectations
of `n,x,p` follow the definitions above. Generalized expectations, Fourier/Hermite
wavefunctions, mode-family completeness, physical units, and numerical matrices
are outside this API.

## Local power series

`power_series(expr; parameter=y, center=0, order=5)` returns an ordinary scalar
expression or `QExpr` through degree five in `y-center`. Higher terms are omitted,
not asserted zero. This is a formal local Taylor polynomial, with no remainder or
convergence-radius claim. The parameter must be an atomic real Symbolics variable;
centers are real scalar expressions independent of it. Complex coefficients and
real-parameter adjoints are supported. Complex parameters/centers are not supported.
Parameter-independent inputs are returned unchanged.

Omit `parameter` to expand a top-level `exp`, `sin`, or `cos` through the
given power of its whole argument about zero. For example,
`power_series(cos(y^2*X); order=4)` keeps `y^8*X^4/24` as the fourth power
of the argument. With `parameter=y`, the same order only keeps terms through
`y^4`. Supply a parameter for a nonzero center or a general expression.

To expand just the cosine in `H = T-EJ*cos(φ)`, use
`power_series(H; at=cos(φ), order=4)`. The series options apply to the
selected target. The traversal replaces every exact occurrence in the original
expression and rebuilds the surrounding operations through their constructors.

```julia
using SymbolicQuantumTheory, Symbolics
@variables y a
H = HilbertSpace(:H)
X, A = operator(:X,H), operator(:A,H)
power_series(exp(y); parameter=y, order=3)
power_series(cos(y*X); parameter=y, order=4)
power_series((A+y*X)^2; parameter=y, order=1)
power_series(exp(y*X)*A*exp(-y*X); parameter=y, center=a, order=5)
```

Products use ordered, degree-limited convolution. The final expression keeps
powers of `y-center`; coefficient normalization uses the existing algebra rules.
Conjugation uses nested commutators and preserves constant exponentials at nonzero
centers. Scalar `exp`, `sin`, and `cos` use composition recurrences; other scalar
functions such as `tan` use successive Symbolics derivatives. Unresolved derivatives
are rejected if their evaluation cannot be represented safely. Differentiation is
currently internal; there is no additional public derivative API.

Operator `exp`, `sin`, and `cos` use ordered powers of their arguments. At a
nonzero constant argument, the series requires that the constant commute with
every retained positive-degree coefficient. For example, `cos(y*X)` works at a
symbolic center, while a generic noncommuting `cos(A+y*X)` requires a custom rule.
Quantum
inverses with parameter dependence, dependent state/mode labels, accumulations,
and formal quantum scalar payloads are rejected. Scalar reciprocal coefficients
are conditional on their symbolic center denominator being nonzero; known poles
are errors. Nonanalytic scalar functions are conservatively rejected. Roots and
fractional powers with a zero center value are also conservatively rejected;
simplify removable cases first or provide a local rule.

Extensions are call-local, with deterministic tuple precedence, followed by
builtins and then scalar differentiation. Return exactly `ctx.order+1` coefficients
in increasing degree, or `nothing` to decline. Coefficients must be independent of
the parameter and preserve scalar/quantum kind and signature. A runnable example
that overrides the scalar exponential rule using its ordinary recursive argument
coefficients is:

```julia
struct MyExpRule end
function SymbolicQuantumTheory.series_rule(::MyExpRule, ::typeof(exp), args,
                                               ctx::SeriesContext)
    only(args) isa QExpr && return nothing
    a = series_coefficients(only(args), ctx)
    c = Any[isequal(a[1],0) ? 1 : exp(a[1]); zeros(Int, ctx.order)]
    for n in 1:ctx.order
        c[n+1] = sum(j*a[j+1]*c[n-j+1] for j in 1:n) * (1//big(n))
    end
    c
end
power_series(exp(y); parameter=y, order=3, rules=(MyExpRule(),))
```

`SeriesContext` exposes `parameter`, `center`, and `order`;
`series_depends(value, ctx)` checks dependence, and `series_coefficients` recursively
expands an argument using the same call-local cache and rules. Do not mutate the
context or input expressions. `max_steps`, `max_terms`, and `max_depth` bound work,
coefficient storage, and traversal/normalization; exhausted budgets raise errors.
Normalization retains its own per-coefficient term/work guards. The series engine
is separate from ordinary `exp`, `expand`, and representation conversion.
There is no public series expression hierarchy, SW solver, BCH logarithm, or
frame-transformation API.

## Static block diagonalization

`schrieffer_wolff` builds an anti-Hermitian generator using `power_series` and a
pluggable `solve_generator` method. `BlockDecomposition` specifies the retained
blocks and ambient space; `transform(A,result)` consistently transforms drives
and observables. See [the SW guide](schrieffer_wolff.md) for the sign convention,
full API, symbolic denominator conditions and current scope.

Multimode occupation functions bind one scalar coordinate per number operator and
shift coordinates independently across ladders. Time-dependent frames use
`|ψ′⟩=U|ψ⟩` and `H′=UHU†+iℏ(∂t U)U†`; observables have no connection term.
`HarmonicSolver` supports scalar-gap eigenoperators and occupation-dependent gaps.
See the [SW guide](schrieffer_wolff.md) for domain, frequency and extension contracts.

`transition_blocks` supports explicit partial elimination, including mixed Pauli
and bosonic transitions and selected harmonics. `TransitionSolver` solves only
the eliminated sector, allowing retained resonant couplings to remain in the
effective Hamiltonian. Its denominator records identify source/target transitions;
no near-resonance threshold is inferred from symbolic parameters.

## Initial categorical kernel

QExpr now supports a second validated signature, `MorphismSignature`, for abstract
objects and arrows with explicit contexts. The existing `Signature` and Hilbert-space
APIs retain their behavior. Relations, strategies and representations are separate;
abstract products have no implicit commutation rule. See [typed maps and abstract
algebras](typed_algebras.md) for the supported capability contracts, exact matrix
checks, trusted-rule boundary and remaining analytic limitations.
