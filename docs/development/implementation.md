# Implementation status

All twelve prototype stages are implemented. This is a working symbolic prototype;
formal operations and deferred domains are described below and in ../src/semantics.md.

| Stage | Delivered |
| --- | --- |
| 1 | Unique primitive spaces/bundles/fibers; structural tensor, section, Fock and sector spaces; immutable unordered signatures |
| 2 | One immutable QExpr/QAtomic representation; structural equality/hash; TermInterface leaf/composite round trips and validated reconstruction |
| 3 | Binary grouped composition; automatic contraction/tensor signatures; duplicate-boundary errors; partial bra-ket contraction |
| 4 | Global/typed identity, typed zero, scalar collection, sum normalization, adjoints |
| 5 | Symbolics real/complex scalars, inert overlaps/traces embedding quantum operands, scope inspection |
| 6 | Native SymbolicUtils constructor/simplify rule groups, defaults, all-required-space extensions, frozen scope, validated results |
| 7 | Pauli, boson and angular generators with an oriented subset of product/adjoint rules; disjoint-space commutation |
| 8 | Primitive/composite state norms, outer contractions, explicit joint EigenFamily, angular constraints/eigenvalues/ladders |
| 9 | Counting/continuous indices and deltas, unevaluated accumulations, finite expansion, capture-avoiding substitution |
| 10 | Trace/explicit-factor partial trace; formal nodes; density assumptions and normalized-projector deductions |
| 11 | Formal integer powers/exponentials, invertibility checks, eigenstate action |
| 12 | Semantic documentation, four runnable examples, regression suite |

## Verification

The initial stages 1–3 gate passed 12 assertions before later layers were completed.
The original completed prototype passed 205 assertions in ten testsets, both
through the direct runner and `Pkg.test(; allow_reresolve=false)`, on Julia 1.13.2.
Its independent review also passed 27 additional assertions.

The shared-state construction and full folder reorganization passed 269
assertions in thirteen testsets. Mathematical display adds 57 regression
assertions in a fourteenth testset (326 total). All four example scripts and all 18
notebook code cells (executed sequentially) also pass.
The regressions cover custom algebra declarations, rule isolation, generator
adjoints and powers, ordinary operator assumptions, and the shared state
construction path (identity, normalization, family constraints, wrappers, and
substitution). The earlier `Pkg.test`
result predates this refactor; the current verification uses the direct runner.

Commands (standard Julia installation):

```sh
julia --project=. test/runtests.jl
julia --project=. -e 'using Pkg; Pkg.test(; allow_reresolve=false)'
```

The implementation session used `JULIA_DEPOT_PATH=/private/tmp/sqm-depot:$HOME/.julia`
to keep cache/log writes outside the read-only home depot. Dependencies were resolved
from cached registry/package data. A registry DNS warning occurred during offline
resolution, but resolution completed and produced a fresh Julia 1.13.2 manifest.
No neighboring project was changed.

## Version and integration policy

The package has a new UUID and does not reuse the older development package identity.
The initial exact dependency baseline is Symbolics 7.46.0, SymbolicUtils 4.51.0,
TermInterface 2.0.1. Julia compatibility starts at the dependencies' 1.10 baseline;
only Julia 1.13.2 was tested here. Broaden dependency compatibility only after running
these semantic checks on each proposed stack.

SymbolicUtils 4.x native walkers ignore custom tree types. A small TermInterface
walker supplies traversal while native regular rules supply matching/replacements.
SU4.51 also inspects vartype before selecting nonnumeric ordered matching, requiring
one narrow compatibility method. Coefficients remain Symbolics expressions rather
than quantum expressions. Scalar equivalence beyond structural canonical forms is
checked explicitly with Symbolics rather than expensive constructor expansion.

## Deliberate prototype limits

The builtin rules form an oriented useful subset, not a complete normal-form engine.
Rule sets are trusted, without consistency/confluence machinery. Unresolved partial
traces, traces, overlaps, integrals, powers and exponentials remain formal. density
properties are declarations or deductions, not numerical certificates. Constraint
functions and label payloads must be immutable/pure in use. Accumulation scope means
surviving expression dependencies, not provenance after cancellation. There is no
numerical matrix representation, QuantumDevices migration, superoperator system,
full continuum/distribution analysis, geometric quantization, or full QFT machinery.


## ContinuousSpace extension

`ContinuousSpace` adds a unique primitive single-degree-of-freedom space and
`canonical_algebra`. The five atomic generators share bosonic ladder rules and
add oriented mixed/quadrature rules. Explicit representation conversions use the
existing TermInterface walker and finite distribution, with exact scalar coefficient expansion during explicit simplification, without a second rewrite
framework or generic reassociation. Labeled mode generators retain their labels
and remain outside these single-mode conversions/families.

Eigenfamilies now expose normalization conventions independently of orthogonality,
plus a reusable family overlap hook. Builtin number, generalized quadrature, and
coherent families validate concrete labels and preserve constraints through state
substitution. Number ladders protect the vacuum endpoint; unknown symbolic
lowering stays formal. Elementary coherent expectations and the second quadrature
moments needed to compare representations are supported. Other cross-family
wavefunctions and completeness relations remain deferred.

## Shared algebra and expression layout

`src/algebra/types.jl` defines one `Algebra` representation. The lowercase
factories under `src/families/` supply Pauli, bosonic, canonical, and angular
momentum declarations alongside their state rules and notation. Generator-product callbacks become native SymbolicUtils
rules guarded by the owning algebra and space; there is no central switch on
algebra subtypes. Optional callbacks provide eigenfamilies and representation
conversions. Shared rule storage loads before spaces, while the algebra engine
loads after expressions, with explicit includes in the package entry point.

`src/qexpression/` owns `QExpr`, atomic constructors, binary composition,
arithmetic overloads, TermInterface integration, and display. Type names and
same-named constructors remain capitalized; factories returning other types use
lowercase names. Folder names are lowercase.

This refactor changes the prototype API: `Operator`, `Ket`, `Bra`, and `Density`
become `operator`, `ket`, `bra`, and `density`. `PauliAlgebra`, `BosonAlgebra`,
`CanonicalAlgebra`, and `AngularMomentumAlgebra` become `pauli_algebra`,
`boson_algebra`, `canonical_algebra`, and `angular_momentum_algebra` factories.
`GenericAlgebra()` becomes `Algebra()`; `RuleAlgebra(rules)` becomes
`Algebra(; rules)`. Examples and notebook source use the new names.

Density declarations now use the same `:operator` atomic representation and
property fields as ordinary operators. `density` supplies convenient defaults;
positivity implies Hermiticity, and Hermiticity, positivity, and unit trace require
endomorphism signatures. False property flags mean unasserted properties.

## Complete feature layout and state construction

The source root now contains only the package module. Implementation lives in
`algebra/`, `spaces/`, `qexpression/`, `states/`, `indices/`, and `operations/`;
each folder has an explicit entry file. Concrete algebras and their state
families live together under `src/families/`. Tests mirror these features, and public exports are centralized
in the package module. The [project guide](project_guide.md) maps ownership and
recommended review entry points.

Both `ket(name, space)` and `ket(family, labels...)` call the internal `build_ket`
constructor. It assembles the output-only signature and shared normalization
metadata, including the generalized-state normalization check. Family validators
remain in the family-based public method. Named kets retain fresh identities;
family members retain structural identities. Both public forms now have `bra`
wrappers. Operators and states continue to share the same `QExpr` representation.

The specialized state factories have been renamed to `fock_state`,
`position_state`, `momentum_state`, and `coherent_state`. Examples, notebook
source, tests, and semantics use these names; the old spellings are not aliases.
Notebook outputs and metadata were preserved during source edits.

User-facing documentation is under `docs/src/`, and working guides and this
status document are under `docs/development/`. The four scripts and notebook
remain under `examples/`, with a new index explaining how to run them.

## Mathematical display

Quantum expressions now support native plain-text and LaTeX MIME display, a
Latexify recipe, and LaTeX arrays. Scalar formatting delegates to Symbolics and
Latexify. Package-owned scalar function heads use downstream hooks for overlaps,
traces, deltas, factorials, and accumulations. Index display metadata retains
unique scalar identity. Binary product grouping remains visible.

The dependency baseline now also includes Latexify 0.16.12 and LaTeXStrings 1.4.1.
The existing semantic suite and display regressions pass. All four example
scripts pass; all 18 notebook code cells execute, with 47 LaTeX outputs generated
through a notebook-like display receiver. This checks MIME generation, not visual
rendering in a browser frontend. Notebook outputs and metadata were preserved;
its presentation helper now calls the package's native display.

## Eigenstate notation metadata

`StateNotation` adds an optional family qualifier and upright/mathematical
lettering choice to `EigenFamily`. Number and angular states show only their
labels; position, momentum, and coherent states use `x`, `p`, and `coh` outside
the ket. Custom families default to their name as an upright qualifier.
Degeneracy remains inside the bracket after a semicolon. Bras put qualifiers on
the left, and formal overlaps retain both sides' qualifiers.

The shared renderer reads this immutable metadata without changing state labels,
identity, normalization, or algebraic rules. The suite now contains 362 assertions
in fifteen testsets, including 36 notation regressions covering built-ins,
customization, numeric coherent amplitudes, overlaps, and preservation through
substitution and display.

## Identity display

Identity rendering now uses `𝕀` in terminal output and `\mathbb{I}` in LaTeX.
Typed identities retain their space qualifier; composite terminal subscripts are
grouped, for example `𝕀_(H ⊗ K)` or `𝕀_(F(H))`. Global identity has no qualifier.
The renderer preserves the signature's factor order and distinguishes identities
from ordinary operators named `I`. Identity operations and zero display retain
their existing behavior.

The full suite passes 378 assertions in fifteen testsets, including terminal,
LaTeX/MIME, tensor-space, Fock-space, and embedded identity display checks. All
four example scripts also pass.

## Compact single-space identities and notebook examples

Identities on one boundary factor now display as `I` in both text and LaTeX;
this includes primitive, continuous, Fock, section, and sector spaces. Explicit
multi-factor identities retain their qualified blackboard-bold notation. The
global `IDENTITY` was unqualified blackboard bold at this checkpoint. The later
[scalar-expression change](../src/scalar_expressions.md) displays the empty
scalar unit as `1`. Domain information remains available through `signature`.

The demo notebook now includes dedicated identity and eigenstate printing
examples, including numeric coherent versus number states, qualified bras and
overlaps, and custom family notation with degeneracy. All 20 code cells were
executed in order and their saved stream/text/LaTeX outputs refreshed (58 LaTeX
outputs). Existing notebook and cell metadata were preserved. The full suite
passes 380 assertions in fifteen testsets.

## Uniform identity notation (current)

All identity expressions now render as `𝕀` in text and `\mathbb{I}` in LaTeX,
with no space qualifiers. This supersedes both earlier identity display choices.
The shared identity-rendering branch applies to global, single-space, and
multi-factor identities. Signatures and algebraic behavior are unchanged.

All 75 mathematical-display assertions pass. All 20 notebook cells were executed
and their saved outputs refreshed; LaTeX outputs were checked for the uniform
identity symbol and absence of identity subscripts.

## Compact composite-space display

`QExpr` display now infers its context from all surviving expression dependencies,
including spaces inside scalar payloads. Non-identity operators on composite
contexts carry space labels. Pure identity factors disappear only in disjoint
endomorphism products; other products retain their grouping. State tensor
products remain explicit. Rectangular operators show input-to-output labels.

`QuantumDisplay(value; space=nothing, explicit=false)` supplies an optional full
space or restores stored tensor factors. It is a presentation view and does not
embed an operator or change its signature. The supplied space must contain all
represented dependencies. Scalar-only combinations use the same view to share
context across scalar terms. Temporary scalar display metadata propagates context
through Symbolics' Latexify recipes without changing original expressions or
replacing the generic Symbolics printers. A narrow SymbolicUtils structural-order
method supports sums of traces with quantum Const payloads; it does not define
numerical ordering on quantum objects.

The full suite passes 430 assertions across sixteen testsets. All four example
scripts pass. The notebook's redundant terminal identity lines were removed,
and tensor examples now live in the composite-systems section. All 21 notebook
code cells executed in order, and their saved text and LaTeX outputs were
refreshed (61 LaTeX outputs).

## Analytic normalization and commutators

Added `expand`, `commutator`, `anticommutator`, and `nested_commutator` as
explicit analytic operations on endomorphisms. The normalizer expands polynomial
expressions into temporary associative ordered words, applies scoped adjacent
product rules, collects scalar coefficients, and reconstructs ordinary `QExpr`
results with repeated factors as powers. It preserves noncommuting order and
supports an explicit ambient space, including for zero/identity results.
Ordinary construction and display retain their existing grouping behavior.

Custom pair rules use signature validation. Repeated-word cycles, growing rewrite
chains, term counts, and work limits are checked. Matrix functions, negative
powers, and state contractions remain opaque. This is not a complete normal-form
solver for arbitrary custom relations. Whole-expression rules remain available
through `simplify`.

The semantics document now records the frame convention, unit-dependent
derivative coefficient, and distinction between expansion, commutator depth and
perturbative order. Series, similarity transformations and SW solvers are future
work; no transformed state object was introduced.

Validation: 541 assertions pass across eighteen testsets, including associative
cancellation, Jacobi and product identities, Pauli/bosonic/angular commutators,
ambient spaces, custom-rule failures, normalization idempotence, and independent
matrix checks of generic nested commutators. All source and test files are
reachable through the explicit include lists.

## Directed formal overlaps

Unresolved overlaps now retain the requested `(bra, ket)` argument order in a
complex-valued `qoverlap` call. Construction no longer sorts states or stores
one direction as a conjugate of the other. Explicit `simplify` applies conjugate
symmetry to bare overlaps and bare overlap coefficients in quantum expressions.
Native scalar arithmetic remains `Complex{Num}`. Structural equality alone does
not apply the conjugation rule; use `simplify(conj(overlap(a,b)))`.

`QuantumDisplay` renders complete overlaps and their conjugates directly as
bra-ket notation, preserving family qualifiers; explicit real/imaginary parts
remain explicit. The notebook helper uses that view for scalar output because
native Latexify may otherwise expose Complex{Num}'s component representation.

The full suite also exposed UUID-dependent independent-factor ordering in analytic
normalization. It now selects the lexicographically smallest word preserving all
overlapping-factor dependencies, rather than relying only on adjacent swaps.
Regression cases cover each ordering of three local operators around an
independent factor. All 570 assertions pass across eighteen testsets.

## Implementation handoff: general power-series expansion

Status: implemented and verified, 2026-12-06. The specification below is retained
as the authorized contract; delivery and verification are recorded after it.

### Goal and agreed public contract

Implement:

```julia
power_series(expr; parameter=y, center=0, order=5)
```

Return the Taylor polynomial through degree `order` in `(y-center)` as an ordinary
scalar expression or `QExpr`, as appropriate. No public `PerturbationSeries`
arithmetic hierarchy and no mandatory result wrapper. Preserve exact coefficients,
noncommuting operator order, and quantum signatures. The result does not contain
an explicit remainder; the docstring must say that terms above the requested
order were omitted, not proven zero. `order=0` returns the center value.

The motivating input must work directly:

```julia
@variables y a
Z = exp(y*X) * A * exp(-y*X)
P = power_series(Z; parameter=y, center=a, order=5)
```

`X` and `A` here are independent of `y`. An optional
`similarity_transform(A,X)` is only a validated constructor for `exp(X)*A*exp(-X)`;
it has no parameter, center, or truncation settings. Add it only after the main
expression API works, using the same implementation path.

Keep algebraic distribution/normalization distinct from Taylor expansion. Do not
redirect `expand`, existing `expand=true` representation conversion, or
ordinary `exp` construction into power-series evaluation. SW generator solving,
block elimination, time-dependent frame transformations, and QuantumDevices
migration are outside this task.

### Phase 1: validate inputs and identify parameter dependence

1. Require an atomic scalar Symbolics variable as `parameter`; reject composite
   expressions, numerical constants, and quantum operators.
2. Require a nonnegative integer order (reject Bool). Require a scalar center
   independent of the parameter. Support exact numerical and symbolic real
   centers in the initial contract, and complex scalar coefficients. Do not
   assume complex/holomorphic expansion is valid for expressions involving
   conjugation. Complex expansion variables/centers may be explicitly rejected
   initially; document that limit rather than applying real derivative rules.
3. Traverse QExpr arguments and scalar payloads using the existing TermInterface
   and substitution interfaces. Quantum atoms declared on fixed spaces are
   independent of the parameter unless their supported payloads contain it.
   In particular, do not overlook dependence inside indexed generators, state
   labels, or formal scalar overlaps wrapping quantum objects as Const values.
4. Parameter dependence in state families, mode labels, bounds, or unsupported
   quantum payloads must yield an informative unsupported-operation error.
   Do not silently treat such dependent atoms as constants or substitute an
   invalid state label to manufacture a Taylor coefficient.
5. Return parameter-independent input unchanged, apart from any explicit ambient
   embedding required by the public contract. Preserve its exact scalar/quantum
   kind and signature. No lexical matching on printed variable names.

Target tests: constants, symbolic centers, absent parameter, invalid parameter,
negative/fractional/Bool orders, center depending on the parameter, and a hidden
parameter in a quantum payload. Ensure input hashes/arguments are unchanged.

### Phase 2: temporary coefficient arithmetic

Use a private coefficient vector or sparse degree map, not a replacement quantum
AST. A coefficient means the coefficient of delta^k, where delta=y-center.
Track calculated degree, coefficient kind, and quantum signature internally.
Private context/working-storage structs are fine; they are not public expressions.

Implement coefficient addition, scaling, ordered convolution, nonnegative integer
powers, and reconstruction. Discard terms whose degree exceeds the requested
order during every intermediate operation. For multiplication:

    (AB)[n] = sum(A[j]*B[n-j] for j=0:n)

Never commute quantum factors. Use exact rational factorial factors and avoid
machine-integer factorial overflow. Preserve typed zero coefficients as needed;
an all-zero quantum polynomial must retain the input signature. Normalization is
explicitly limited to coefficient calculations; do not destructively expand the
original expression or unnecessarily expand powers of `(y-center)` on output.

Support additive/scaled/product QExpr trees and scalar Symbolics expressions.
Use existing validated constructors and ambient-space inference. Do not infer
numerical tensor order from symbolic signatures. For commutator/conjugation
calculations, embed local coefficient operators consistently in the union of
operand supports, including terms that become identities.

Implement reciprocal scalar series when the center coefficient is invertible,
with recurrence rather than full derivative expansion. This supports scalar
quotients and negative integer scalar powers. Known zero denominators are errors.
For symbolic nonzero denominators, return formal rational coefficients and document
that the expansion is conditional on the denominator being nonzero. Quantum
inverses require their existing declared-invertibility contract plus a correct
ordered recurrence, or must explicitly decline if that cannot be established.

Target tests: `(A+y*B)*(C+y*D)` through orders 0, 1, 2; exact coefficients at a
symbolic center; scalar division; typed cancellation; and nested products proving
that coefficients above the cutoff are not unnecessarily generated.

### Phase 3: differentiation fallback

Provide a reusable differentiation implementation for the supported AST. Prefer a
public `differentiate(expr, parameter)` if its semantics are sufficiently stable;
otherwise keep it internal and document the power-series fallback explicitly.

Delegate scalar calculus to the installed Symbolics API. Preserve ordered quantum
product rules, linearity, scalar scaling, and parameter-independent atoms. For
positive integer operator powers, use the ordered product rule, not
`n*A^(n-1)*differentiate(A,y)`. For a real parameter, differentiation commutes with
adjoint; complex coefficients still conjugate normally.

Unknown scalar functions with supported Symbolics differentiation use Taylor's
formula:

    coefficient[n] = derivative(expr, parameter, n) evaluated at center / n!

Compute successive derivatives incrementally. Use a private shifted variable or
another binding-safe method so substituting the center does not accidentally
replace a derivative's differentiation variable with a number. A remaining
symbolic derivative is acceptable only if its evaluation at the center is
represented faithfully and it has no unintended dependence on `parameter`.
Otherwise raise an actionable unsupported-derivative error. Never assign zero
because a derivative is unknown.

Do not apply scalar chain rules to operator exponentials/functions without proving
commutation. A general derivative of `exp(G(y))` is not `exp(G)*G'`.

Target tests: scalar function absent from the rule registry but supported by
Symbolics (e.g. tan), a nonlinear composition, real-parameter adjoints with complex
coefficients, ordered differentiation of `(A+y*B)^2`, and an unsupported dependent
quantum function. Include a test showing that the fallback is genuinely used.

### Phase 4: extensible series-rule repository

Organize built-in function rules in a separate folder/module include group.
Use a small Julia multiple-dispatch protocol or an explicitly supplied immutable
rule collection; avoid a process-global mutable registry or monkey-patching
Symbolics' generic functions. Expose and document the minimal extension hook.

The hook must identify the function head, original arguments, and a context with
parameter, center, requested order, dependency checks, and recursive coefficient
access. A matching rule returns Taylor coefficients in the same private contract;
`nothing` means decline and try differentiation. Invalid/singular input is an
error, not a decline that silently invokes an inappropriate fallback. Validate
returned coefficient count/degree, parameter independence, and quantum signatures.
Only export context types/helpers actually needed by extension authors.

Built-in initial coverage:

- Scalar exp, sin and cos, including analytic scalar argument composition.
- Existing scalar arithmetic and integer powers through the common coefficient
  arithmetic above.
- The existing QExpr operator exponential, with the noncommutative restrictions
  in the next phase.

Scalar formulas must not dispatch onto quantum arguments accidentally. Operator
sin/cos constructors are not required for the initial implementation: the current
package does not expose them. Any added operator function must also have complete
TermInterface, adjoint, substitution, display, and validation support.

Target tests: a user-defined registered rule, deterministic precedence, a declined
rule reaching differentiation, malformed rule rejection, and independence between
calls using different extensions. Documentation must show a runnable custom rule.

### Phase 5: general exponential series

For an operator exponent G(delta) with G(0)=0, compute exp(G) by ordered truncated
series multiplication, retaining only the needed degrees. If the lowest nonzero
power of G is r, no more than floor(order/r) exponential terms are needed. Order
zero is the correctly typed identity.

For a scalar exponent, use the scalar rule about its center value.
For a parameter-independent operator exponent, retain the exact exp(G0).
For `G=G0+R(delta)` with G0 independent and [G0,R]=0 provable using supported
normalization, an exact constant exponential times the zero-centered series is
valid. Do not use that factorization for unproven/nonzero commutators.

An arbitrary noncommuting nonzero G0 needs Frechet/Duhamel calculus or a closed
commutator-space method. That is not part of the first implementation. Try a
valid registered rule or derivative fallback; if neither exists, report this
specific obstruction. A depth cutoff is not a substitute for Taylor order.

Target tests: exp(y*X) at zero and symbolic nonzero center; exp(y*X+y^2*B) at zero;
constant exponentials; commuting constant pieces; rejection of an unsupported
exp(A+y*B) with [A,B] nonzero. Compare supported finite-matrix cases against
independent matrix-exponential evaluations at small parameter offsets.

### Phase 6: exponential-conjugation optimization

Recognize contiguous exact conjugation patterns even when ordinary multiplication
has a different binary association:

    exp(G(y)) * B(y) * exp(-G(y))

Use a read-only ordered-factor view; never reorder noncommuting factors to invent
a match. Check the opposite exponents structurally or by a supported exact
normalization. Do not rely on rendered strings. Products which do not match use
the general series traversal.

For G(0)=0, use nested commutators with coefficient arithmetic and truncate at each
step. Support a parameter-dependent middle operator B(y) and nonlinear G(y).
Do not hard-code only `y*X` or a parameter-independent A.

For `G(y)=y*X`, X independent, and center a, use the exact commuting split
`exp(y*X)=exp(a*X)*exp((y-a)*X)`. With B(y)=sum(B[k]*(y-a)^k), the degree-n
coefficient is:

    exp(a*X) * sum(ad_X^(n-k)(B[k])/(n-k)! for k=0:n) * exp(-a*X)

Retain the outer constant exponentials exactly. At a=0 this reduces to the usual
nested-commutator series. Extend to a scalar coefficient f(y)*X using the same
commuting split when supported. General noncommuting constant exponent pieces
must follow the restriction above.

Optimization must return the same polynomial as the unoptimized convolution
where both are supported. Provide an internal testable way to compare paths;
no public optimization switch is required. Do not automatically compute a BCH
logarithm for a sequence of transformations.

Target tests: requested `exp(y*X)*A*exp(-y*X)` through order 5, symbolic center,
order zero, commuting X/A, variable middle operator, nonlinear zero-centered
G, equivalent binary associations, and an unmatched exponential product. Test
inverse transformation and Hermiticity preservation modulo the cutoff.

### Phase 7: errors, resource bounds, and semantics

Errors should identify the unsupported function/subexpression and parameter/center.
Cover poles at the center, nonanalytic expansions when detectable, unresolved
derivative evaluation, and unsupported noncommuting constant exponents. Symbolic
results are formal local Taylor polynomials, not convergence-radius claims.

Use call-local caching and explicit expansion budgets compatible with expand's
existing max_steps/max_terms/max_depth conventions where appropriate. Do not build
huge intermediate expressions only to truncate them afterward. Preserve existing
scalar assumptions and direct overlap argument ordering, hbar display metadata,
state constraints, and immutable inputs. Do not alter unrelated algebra/printing
semantics to make a series test pass.

### Phase 8: layout, documentation, notebook, verification

Suggested source ownership (adapt minimally to existing includes):

    src/series/rules/derivative_fallback.jl
    src/series/series.jl
    src/series/context.jl
    src/series/coefficients.jl
    src/series/power_series.jl
    src/series/rules/elementary.jl
    src/series/rules/exponential.jl
    src/series/conjugation.jl

Keep one package module with explicit includes and exports. Lowercase function
and folder names; uppercase only actual types and their matching constructors.
Tests mirror ownership and are explicitly included in test/runtests.jl.
Use a small number of cohesive files rather than empty scaffolding.

Update semantics and project-guide docs with the exact API, omitted remainder,
center/parameter assumptions, extension example, and unsupported operator cases.
Add notebook examples for:

1. Scalar expansion at zero and nonzero centers.
2. Ordered operator-polynomial coefficients.
3. Exponential conjugation through a readable order, with an assertion through 5.
4. Nonzero-center conjugation retaining exact constant exponentials.
5. A derivative-fallback example.

Retain the notebook's `NotebookResults` aligned LaTeX helper and quantum scalar
view. Do not go back to separate println labels or Markdown document LaTeX.
Rerun every code cell and refresh saved outputs; verify math blocks and assertions.
Existing execution helpers are under /private/tmp/sqm-notebook-refresh; regenerate
its source files and mapping if notebook cells change. Do not assume its old cell
count. Improve or replace the runner if needed without adding an unnecessary
runtime dependency to the library.

Run the full Julia suite once the implementation is integrated. Current baseline:
576 passing assertions in eighteen testsets, and 25 executed notebook code cells.
Use `JULIA_DEPOT_PATH=/private/tmp/sqm-depot:$HOME/.julia julia --project=. test/runtests.jl`.
The source tree has no Git metadata in this environment; do not require a branch,
commit, or worktree to proceed. Preserve existing user changes.

### Completion criteria and handoff report

Complete the accepted API, coefficient engine, rule extension mechanism,
derivative fallback, supported operator exponentials, conjugation optimization,
documentation, tests, and notebook refresh. No new public series expression type.
Report actual checks and limits, with concrete examples around zero and nonzero
centers. Do not claim arbitrary operator-function derivatives, SW, or frame
transformations are implemented. If a mathematically necessary limitation differs
from this specification, state it explicitly rather than substituting an invalid
commutative formula. Begin implementation directly; this handoff is authorization
for the scoped code, tests, and documentation changes.


## General power-series delivery (2026-12-06)

Implemented `power_series(expr; parameter, center=0, order)` with ordinary scalar
or QExpr results, exact rational coefficient arithmetic, ordered convolution,
scalar reciprocal recurrence, call-local caching and expansion budgets. No public
series expression hierarchy was introduced. The private coefficient engine and
separate scalar/exponential rules live in `src/series/`; internal ordered
polynomial differentiation and the Symbolics fallback live in
`src/series/rules/derivative_fallback.jl`.

The exported extension protocol consists of `series_rule`, `SeriesContext`,
`series_coefficients`, and `series_depends`. Immutable per-call rule tuples run in
deterministic order before builtins and differentiation, with output count,
dependence, kind and signature validation. The semantics guide contains an
executed custom exponential-rule example. Unresolved derivative evaluations are
rejected rather than losing their bound variable or assigning zero.

Operator exponentials use degree-limited ordered powers at a zero center exponent,
or an exact commuting constant split proven by existing commutator normalization.
Conjugation recognizes contiguous factors across binary associations, supports
nonlinear exponents and dependent middle expressions, and retains exact outer
exponentials at symbolic nonzero centers. A private unoptimized path is compared
against it in tests. For example, `exp(y*X)*A*exp(-y*X)` expands at zero to
`A+y*commutator(X,A)+y^2*nested_commutator(X,A,2)/2+…`; at center `a`, the
corresponding displacement polynomial stays between `exp(a*X)` and `exp(-a*X)`.
Constant powers exposed by truncation stay compact instead of expanding long
operator words.

Limits: real atomic parameters and real parameter-independent centers only;
complex coefficients are supported. Dependent state/mode labels and formal quantum
scalar/accumulation payloads, dependent quantum inverses, and unproven noncommuting
constant exponential pieces raise errors. Symbolic reciprocals are conditional on
a nonzero center denominator. Roots/fractional powers at zero are conservatively
rejected, including cases needing prior simplification. Differentiation remains
internal. No optional similarity constructor, SW solver, BCH logarithm, or frame
transformation was added. Returned polynomials omit higher terms and make no
convergence claim.

Verification: the direct full Julia runner passes **666 assertions in 21 testsets**
(576 existing plus 90 new). New coverage includes symbolic centers, exact scalar
coefficients, derivative fallback, custom-rule isolation and validation, hidden
payloads, poles, noncommuting products, conjugation/inverse/Hermiticity identities,
typed zeros and ambient spaces, cutoff/budget checks, and independent 2×2 matrix
exponential comparisons. All **29 notebook code cells** were rerun and saved outputs
refreshed; all **27 aligned LaTeX outputs** were checked for math delimiters and the
preserved `NotebookResults` helper. The notebook includes zero/nonzero-center scalar
series, ordered operator coefficients, a conjugation assertion through degree five,
nonzero-center conjugation, and a derivative-fallback example.

All four example scripts also pass. Their run exposed a stale structural-overlap
assertion in the former states-and-traces script; it now explicitly simplifies both
sides, matching the existing directed-overlap contract without changing algebra
or printing behavior.

## Static SW implementation plan (2026-12-06)

1. Add a block decomposition with a linear diagonal-part callback and a validated
   orthogonal-projector constructor. Keep projection separate from basis reduction.
   Validate identity, complement, idempotence and adjoint consistency on used inputs.
2. Add a pluggable generator-solver protocol. The initial eigenoperator solver
   accepts declared eigenoperators and scalar transition energies, verifies their
   commutator equations, and solves their linear span without assuming that normal
   form's monomials are individually eigenoperators. Record symbolic nonzero
   denominator conditions and reject resonances or uncovered terms.
3. Add static, zero-centered SW using the convention exp(S)*H*exp(-S). Obtain H0
   and perturbative coefficients using the existing series engine. At each order,
   solve [H0,Sn]=off(Rn), enforce the off-diagonal anti-Hermitian gauge, and verify
   residual cancellation. Retain full transformed/effective Hamiltonians,
   generator, order, parameter, conditions, and residual in a result record.
4. Reuse the result to transform arbitrary operators/drives through an order no
   higher than the calculated generator. Do not introduce another expression type
   or hard-code a second-order Hamiltonian formula.
5. Test two-level shifts through fourth order, dispersive spin-oscillator shifts
   and transformed drive through second order, projector and callback blocks,
   custom solvers, invalid decompositions, resonances, and independent finite-matrix
   checks. Formal scalar denominator assumptions must be explicit in results.
6. Document extension contracts and scope; add runnable notebook examples and
   refresh all saved outputs. Run the full suite and existing examples. General
   nonlinear occupation-denominator solvers, time-dependent SW and automatic
   retained-space identification are later extensions.

## Static SW delivered and verified (2026-12-06)

The six steps above are implemented in `src/perturbation/`, with explicit includes
and public exports. `BlockDecomposition` accepts validated projectors or a linear
block-map callback. `EigenoperatorSolver` handles scalar gaps, including declared
linear combinations and overcomplete spans, and records symbolic nonzero
conditions. Custom generator solvers use the same independently checked contract.
`schrieffer_wolff` builds S recursively using the existing `power_series` engine;
`transform(A,result)` reuses that generator for drives and observables. All
expression fields remain ordinary `QExpr` values on the full ambient space.

Validation: **721 tests pass in 24 testsets**, including 55 SW checks. New tests
cover projector rejection, callback signatures, inferred/declared eigenoperators,
incomplete and overcomplete spans, resonances, custom-solver validation,
Hermiticity, order-zero and already-diagonal Hamiltonians, fourth-order two-level
shifts, dispersive spin–oscillator shifts, parameter-dependent drives and ambient
support. Independent 2×2 matrix exponentials verify unitarity, the transformed
Hamiltonian, exact-spectrum agreement through the retained order, and the leading
fifth-order off-diagonal error. All four standalone examples pass.

All **32 notebook code cells** were executed and saved outputs refreshed; the
**30 aligned LaTeX outputs** retain math delimiters and label/result alignment.
New cells show fourth-order two-level SW and second-order spin–oscillator SW,
with transformed drives and explicit nonzero-gap explanations. Mathematical
parameters use plain Greek symbols. API and extension contracts are documented
in `docs/src/schrieffer_wolff.md` and linked from the README and project guide.

Remaining scope: time-dependent frame terms, operator-valued energy-denominator
solvers, automatic block identification and reduced-space basis construction.
A vanishing stored residual means cancellation through the requested order;
symbolic denominator conditions are not convergence or numerical error bounds.

## Occupation-dependent SW plan and implementation (2026-12-06)

The next analytic layer uses the existing QExpr/series/SW infrastructure:

1. Represent scalar functions of a bosonic number operator as ordinary QExpr nodes.
   Normalize products as L_k*f(n), applying shifts and exact ladder contractions;
   preserve adjoints, signatures, substitution, series and mathematical display.
2. Extend the generator-solving protocol with `OccupationSolver`. Compute the
   right-side gap E(n+k)-E(n), record transition-domain nonzero conditions, reject
   known resonances, and allow explicit source-level checks without truncation.
3. Validate a weakly driven Kerr oscillator through second order, including the
   induced two-quantum generator coefficient, energy shift and transformed drive.
   Compare against finite matrices only away from the upper boundary and check
   the harmonic limit independently.
4. Expand the notebook with function-shifting and number-state examples, compact
   verified Kerr formulas, separated drive corrections, gap conditions and a
   deliberately rejected resonance. Refresh saved math outputs and document scope.

Implementation is in `src/operations/occupation/functions.jl` and
`src/perturbation/solvers/occupation.jl`, with integration into normal forms,
adjoints, inverses, TermInterface reconstruction, substitution, differentiation,
series, number-state action and native display. The SW recursion is unchanged.
Known function poles are rejected during explicit evaluation. The initial solver
handles one unlabeled oscillator; active multimode and mixed spin-function
expressions and custom rewrite rules in this normal form fail explicitly.

Verification: **830 tests pass in 27 testsets**, including 109 new checks for
occupation-function ordering/calculus, nonlinear SW and resonance contracts.
The independent 14-level matrix oracle checks the low five levels for unitarity,
energy shifts, transformed drives and third-order residual scaling. All four
standalone example scripts pass. All **37 notebook code cells** were rerun and
saved outputs refreshed; **39 math outputs** have valid delimiters with labels
and results kept together. Compact drive components are verified against the
computed transformation before display. The private bound occupation coordinate
does not leak into terminal or LaTeX notation.

## Multimode and time-dependent plan (2026-12-07)

1. Extend occupation functions to tuples of number operators, with bound
   coordinates, vector shifts, exact mode-wise ladder contractions, and ambient
   signatures. Preserve single-mode APIs, substitution, series and display.
2. Extend OccupationSolver to E(n₁,…,nₘ), using right-side differences
   E(n+k)−E(n). Track source-domain gap conditions and supplied joint-level checks.
   Validate symbolic coupled-mode gaps and second-order nonlinear energy shifts
   against independent finite matrices away from the truncation boundary.
3. Add general time-dependent unitary frames for |ψ′⟩=U|ψ⟩, using
   H′=UHU†+iℏ(∂t U)U†. Validate unitarity through the retained order. For exp(S),
   use the ordered commutator series for the derivative connection term.
4. Extend the existing SW driver to [H0,Sn]−iℏ∂t Sn=off(Rn), with a solver
   extension protocol and an analytic finite-harmonic eigenoperator solver.
   Track shifted resonance denominators, preserve static behavior, and test
   independently against matrix exponentials with numerical time differentiation.
5. Expand and rerun the notebook, document conventions and current solver scope,
   and run the full regression suite and standalone examples.

## Multimode and time-dependent delivery verified (2026-12-08)

All five steps above are complete. Tuple occupation functions and vector-shift
normalization support joint number-state action, substitution, adjoints, series,
and native display. OccupationSolver computes general E(n+k)−E(n) denominators
with transition-domain and joint-level conditions. HarmonicSolver accepts either
EigenoperatorSolver or OccupationSolver, adding ℏν to each transition gap.

`frame_transform` implements UHU†+iℏ(∂t U)U† and verifies retained-order unitarity.
For exp(S), the derivative connection uses the ordered nested-commutator series;
the general coefficient path remains available for other unitary expressions.
The existing SW recursion now accepts time and hbar, validates the differential
generator equation, and records that convention in the result. Static behavior
is preserved. Nonharmonic generator equations use `solve_time_generator`.

Final verification: **945 tests pass in 33 testsets**, including 115 new checks.
Independent finite matrices verify coupled nonlinear mode shifts and transformed
observables away from the truncation boundary. Independent matrix exponentials
and centered numerical time derivatives verify time-dependent frame signs,
effective Hamiltonians and third-order residual scaling. Tests also compare the
exponential connection expansion with a general polynomial unitary, exercise
multiple harmonics, reject resonances, and combine driven multimode occupation
gaps with the time-dependent SW driver. All four standalone examples pass.

All **44 notebook code cells** were rerun and outputs saved; **49 aligned math
outputs** have valid delimiters and no leaked bound-coordinate names. New sections
cover multimode shifts and joint states, nonlinear exchange SW, transformed
observables, a general frame connection, harmonic driven-spin SW, drive resonance,
and driven nonlinear exchange with frequency-shifted occupation-gap conditions.

Current limits are explicit in the SW guide: unlabeled bosonic modes for the
occupation normal form; no mixed spin-function rewrite algebra or automatic
resonant-block construction; finite harmonics and time-independent H0 for the
built-in time-dependent solvers. Multivariate resonance sets outside the checked
levels and coordinate rays remain conditions. Large symbolic rational fractions
can be expensive; scalar simplification cost is not bounded by expansion budgets.

## Retained-transition plan and implementation (2026-12-08)

1. Inspect the two QuantumDevices dev tutorials and preserve their actual physical
   Hamiltonians, unit conventions and target transitions in an analysis roadmap.
2. Extend occupation-function normalization to mixed Pauli/bosonic expressions,
   using exact matrix-unit multiplication internally and ordinary QExpr output.
3. Add explicit retained-transition predicates with occupation/spin changes and
   optional harmonic frequencies. Require adjoint closure and identity retention;
   use the same block-map validation and SW recursion as existing decompositions.
4. Add TransitionSolver for E_target(n+k)−E_source(n), with a HarmonicSolver
   extension adding ℏν. Solve only the eliminated remainder and preserve explicit
   denominator/source-domain conditions.
5. Verify retained resonant spin–oscillator exchange, counter-rotating shifts,
   transformed drives, selective harmonic retention and coupler-mediated exchange.
   Compare to full elimination, reject improperly eliminated resonances, and check
   the spin–oscillator result against independent finite matrices.
6. Expand the notebook with these comparisons and the three-mode coupler reference;
   document what remains before quantitative analysis of the two real tutorials.

Implementation lives in `src/operations/occupation/transition_algebra.jl` and
`src/perturbation/solvers/transitions.jl`. Existing occupation functions, BlockDecomposition,
SWResult, general frames and the order-by-order driver remain the shared expression
and execution paths. The dev examples were inspected remotely; their expensive
numerical builds/calibrations were not run and their source repository was not
modified. The roadmap is `docs/development/quantumdevices_analysis.md`.

Verification: **1,002 tests pass in 37 testsets**, including 57 new checks for
mixed function/spin algebra, retained resonant exchange, full elimination away
from resonance, selective harmonic retention, invalid masks and declarations,
occupation-dependent spin splittings, and direct/mediated coupler exchange.
Independent finite matrices verify the resonant spin–oscillator Hamiltonian and
transformed drive away from the truncation boundary, including third-order
residual scaling. All four standalone example scripts pass.

All **49 notebook code cells** were rerun and saved outputs refreshed; **54 math
outputs** have valid delimiters and no leaked occupation-coordinate names. The
new cells compare partial and full elimination, demonstrate a rejected attempt
to eliminate a resonance, retain a resonant drive harmonic, and derive the
three-mode mediated exchange coefficient. The new direct-exchange parameter is
`j`, preserving the earlier angular-momentum `J` binding.

The linked QuantumDevices roadmap records both inspected dev tutorial sources,
their physical interactions and GHz/ns convention, and concrete remaining work:
multilevel transmon energy/charge operators, state-resolved retained domains,
sideband matrix elements and Stark shifts, nonlinear ZZ/leakage sectors, and
controlled shaped-envelope/flux-dependent-H0 analysis. No full tutorial gate or
calibration fidelity is claimed by these reference models.

## Prescribed perturbative similarity workflow (2026-12-09)

Added the prescribed-similarity example as a bridge between general series
expansion and the existing SW solvers. It prescribes `H=H0+y*V` and
`S=y*S1+y^2*S2`, computes `exp(S)*H*exp(-S)` through cubic order, and checks the
result against independently written nested-commutator coefficients. The cubic
coefficient includes both mixed S1/S2 nestings; neither commutativity nor a
third-order generator term is assumed.

A concrete two-level example uses Hermitian Hamiltonian coefficients and
noncommuting anti-Hermitian generator coefficients. Direct 2×2 matrix exponentials
check the polynomial independently, with residuals decreasing by approximately
16 when the real parameter is halved. The regression test also checks each
truncation separately, optimized versus ordinary convolution, inverse
transformation, Hermiticity, signatures, and positive/negative parameter values.
No new transformation API or solver was needed; existing SW, frame, occupation,
and transition implementations are preserved.

The notebook includes the hand-derived coefficients and the numerical residual
check immediately before its static SW section. Its aligned `NotebookResults`
helper remains unchanged. The SW guide and examples index link the runnable
workflow. Obsolete notes saying that series/frame/SW tools were unimplemented
were corrected to reflect the existing implementation. A prescribed generator
is not claimed to eliminate off-diagonal couplings; that is the subsequent
block-selection and generator-solving step.

Verification: **1,015 assertions pass across 38 testsets** (13 new checks).
The standalone example passes its symbolic and matrix assertions. All **51
notebook code cells** executed successfully and their saved outputs were refreshed;
all **56 math outputs** passed delimiter checks, including the new aligned blocks.

## Package rename (2026-12-09)

The package is now **SymbolicQuantumTheory.jl**, with Julia module
`SymbolicQuantumTheory` and entry point `src/SymbolicQuantumTheory.jl`.
Use `using SymbolicQuantumTheory`. The name reflects the package's symbolic
operator, field, effective-theory, and transformation scope. Its UUID
`e9478f29-3415-49ea-bbc4-25a80958427f`, version `0.1.0`, and dependency versions
are preserved; the local manifest's package entry was renamed and checked with
`Pkg.resolve()`.

All imports, qualified extension methods, test aliases, documentation links,
and notebook bootstrap checks use the new name. The then-single interactive
tour has since been split into [topic notebooks](../../examples/README.md).
The checkout directory keeps its current filesystem location.

Verification under the new name: **1,015 assertions pass in 38 testsets**,
all five standalone examples pass, and all **51 notebook code cells** executed
successfully. Saved outputs were refreshed and all **56 math outputs** passed
delimiter checks. The notebook startup message now reads the module name rather
than the checkout folder name. The package loads with its original UUID.

## Initial categorical/algebraic kernel: phases 0–2 (2026-12-09)

Implemented the first executable checkpoint from the revised migration plan. The
pre-change baseline passed 1,015 assertions. The dependency audit and typing decisions
are recorded in [categorical_kernel.md](categorical_kernel.md).

`MapContext`, `MapObject` and `MorphismSignature` supply explicit typed objects and
arrows without inventing Hilbert spaces. QExpr now accepts either the existing
space signature or a morphism signature; it remains the one public expression AST.
Typed composition, identity/zero maps, parallel linear combinations, dagger and
strict ordered tensor operations use explicit capabilities. There is no automatic
swap or trace. Context and actual object identities participate in equality/hash
and structural ordering, independently of display names.

`AlgebraPresentation` declares a single-carrier free algebra, refined immutably
with `AlgebraRelation` equations. `RewriteStrategy` selects relation-derived leading
words separately from the equations. `TrustedRewrite` adapts explicitly trusted
native callbacks with output/context/generator validation. Ordered polynomial
normalization has call-local caches, cycle checks and work/term/depth budgets.
Nothing is installed process-globally, and different generator names do not imply
a nonzero commutator as an added assumption.

`MatrixRepresentation` checks all defining relations and self-adjoint generator
images, defaulting to exact numeric equality and copying mutable matrix inputs.
`AlgebraHomomorphism` checks source relations in a selected target presentation and
supports composition, including with a target matrix representation. A nonfaithful
image does not add identities to the source algebra. The Pauli example checks all
nine products independently against 2×2 matrices; the canonical example compares
the two orientations of XP-PX=iI without claiming a finite CCR representation.

The [public guide](../src/typed_algebras.md), new
[standalone example](../../examples/typed_maps_and_geometry.ipynb), and three notebook cells
show typed maps, explicit relation orientation, and representation isolation.
The notebook's aligned result helper is preserved.

Verification: **1,195 assertions pass in 41 testsets**, including all 1,015 baseline
checks and 180 new checks. The 180 kernel assertions were rerun after the final
rule-budget/finite-pivot validation changes. All **six standalone scripts** pass.
All **54 notebook code cells** executed successfully and saved outputs were refreshed;
all **59 math outputs** passed delimiter checks. Documentation links were checked.

Remaining scope is explicit: geometric constructors have not yet migrated; general
multi-object presentations, arbitrary functors, braiding/fermionic contexts,
analytic domains, and general scheme/sheaf support are not implemented. Abstract
exponentials, series, derivatives, frames and trace operations are rejected until
their capability/analytic contracts are supplied. Existing represented quantum
operations, SW, occupation functions and frames retain their tested behavior.

## Geometry and single-space bridge (2026-12-09)

Phases 3–4 now have an initial implementation in `src/geometry`: explicit bases,
vector fibers, bundle maps, measures, section/Hilbert models, executable finite
sections and weighted kernel maps. Hilbert/continuous spaces hold explicit
representations; checked operator realizations connect abstract presentations to
existing Pauli calculations. Continuous completion and Schwartz domains remain
declarations. See `docs/src/geometric_models.md` for contracts and limitations.

Validation: 1,269 passing assertions across 43 testsets; all seven
example scripts pass. The notebook was executed and saved with 56 code cells
and 61 aligned LaTeX outputs. `git diff --check` passes.

## Finite composite checkpoint (2026-12-09)

Phase 5 adds model occurrences, finite direct sums/tensors, explicit symmetry,
coherent maps and finite duality, embeddings, projector-backed sectors and typed
partial trace. Legacy signatures expose an ordinary symmetric context; composite
model adapters preserve their existing order convention. Bundle fiberwise/external
products remain distinct from state-space tensors. See
[contracts and limits](../src/composite_models.md) and the maintained
[remaining-work checklist](migration_progress.md). Fock/statistics is phase 6.

Phase-5 verification: 1,356 passing assertions across 45 testsets,
all 8 example scripts, and 58 executed notebook code cells with 63 aligned LaTeX
outputs. The next checkpoint is phase 6; see `migration_progress.md`.

## Finite Fock/statistics checkpoint (2026-12-09)

Phase 6 adds explicit finite occupation models, CAR/CCR-boundary checks, parity-safe
embeddings, signed exchange, finite Γ/dΓ lifts, and direct-sum factorization maps.
The phase-braid test prevents an involutive-swap assumption. Legacy and typed
exchange paths are guarded against silently applying ordinary rules to fermions.
See [contracts and exchange audit](../src/fock_models.md) and
[remaining work](migration_progress.md). General symbolic graded rewrites and
unbounded lifts remain unsupported; phase 7 is the next migration checkpoint.

Phase-6 verification: Validation: 1,462 passing assertions across 48 testsets; all 9 example
scripts pass. The notebook has 60 executed code cells and 65 aligned LaTeX outputs.
`git diff --check` passes.

## Supported calculus/solver checkpoint (2026-12-09)

Phase 7 reuses series, derivatives, frame and SW drivers with typed objects and
explicit finite realizations. Matrix-unit expressions expose scalar parameters to
substitution/calculus. Finite state, density, occupation and block constructors
supply checked capabilities. Variable-fiber calculus and unsafe legacy solver
mixing are rejected. See [typed calculus](../src/typed_calculus.md) and
[migration progress](migration_progress.md). Phase 8 now adds optional theory records,
finite states/lattices, explicit transport, declared fields/locality, and rational
polynomial/module adapters. See the [extension guide](../src/theory_extensions.md)
and [future roadmap](future_roadmap.md). Phase 9 is verified in [migration progress](migration_progress.md).

Phase-7 verification: Validation: 1,549 passing assertions across 51 testsets; all 10 example
scripts pass. The notebook has 62 executed code cells and 67 aligned LaTeX
outputs. `git diff --check` passes.

## Local coordinate transformations and family separation (2026-12-10)

The explicit transformation selector on `rewrite` preserves the existing
operator-basis shorthand and the constructor-only, single-pass contract.
The oscillator and Cartesian configuration families have independent hooks.
The legacy canonical defaults retain the combined dimensionless convention.
An explicit one-pair bridge represents an oscillator on a chosen Cartesian
coordinate without identifying its state space or inferring units.

The local chart layer keeps one physical base and separate typed section
carriers, with scoped inverse/metric conditions and explicit densities.
Chart rewrites transport scalar expressions, local sections, supported
ordered differential operators and full-patch formal chart integrals.
The hydrogen example checks Cartesian–spherical kinetic action, orbital
separation and weighted-to-flat radial action. The layer does not implement
a global atlas, Hilbert basis changes, general operator domains, or
quantization. See the [public contract](../src/coordinate_transformations.md)
and the [implementation checklist](target_space_coordinates_plan.md).

Verification: 2,168 passing assertions across 80 testsets, plus the
hydrogen and legacy continuous-space examples and the public guide's Julia
snippets. The notebook was not changed. The documentation links and
`git diff --check` pass.

## Independent topic notebooks (2026-12-10)

The [example index](../../examples/README.md) now links nine notebooks that
each run in a fresh Julia session. The hydrogen notebook derives the chart
measure and angular quantization conditions, checks both orbital differential
actions on explicit normalized harmonics, and defines its own joint
eigenfamily. It also checks separation and the regular 1s radial candidate.
The monolithic tour and standalone scripts are retired. Their worked
calculations are grouped by topic, and the prescribed-similarity regression
owns its independent reference calculation under the test tree.

Verification: 2,168 assertions across 80 testsets. The independent notebook
runs executed 106 code cells and saved 89 LaTeX outputs. KaTeX checked those
outputs and 304 Markdown math fragments, XeLaTeX compiled the combined
check, and the aligned result helper remains unchanged in each notebook.
