# Basis-independent traces and subsystem reductions

See [traces and density operators](../../examples/finite_trace.ipynb)
and [reducing a Bell pair](../../examples/bell_reduction.ipynb) for the
quantum API. The core [finite map trace](../../src/core/algebra/trace.jl)
also accepts an explicit orthonormal list as computational evidence.

## Public API

| Call | Result |
| --- | --- |
| `tr(A)` | Scalar trace over all exposed systems of an endomorphism. An unresolved trace stays symbolic. |
| `Spec(A)` | Formal spectrum of the operator. Repeated eigenvalues contribute according to their algebraic multiplicity in a finite spectral sum. |
| `ptrace(A, b)` | Trace out the system of algebra instance `b`, retaining the other systems. |
| `ptrace(A, (b, c))` | Trace out a set of systems in one operation. Tuple order has no physical meaning. |
| `density(ψ)` | Build `ψ * ψ'` for a normalized ket. |
| `density(ρ)` | Validate a positive operator of trace one and return the original expression. |
| `density_conditions(ρ)` | Return the remaining conditions for that validation. |

Continue extending Julia's `LinearAlgebra.tr`. Keep `relations` scoped
and use `max_terms` to bound enumeration and expansion. Use the existing
canonical roles to distinguish a ket from an operator. Ordinary matrices
retain their Julia methods.

The quantum trace takes no basis or `labels` argument. To inspect
a finite compression, take the matrix trace of
`operator_matrix(A, z; labels=0:3)` for numeric entries. Equivalently,
form `P = resolution(z; labels=0:3)` and trace `P * A * P` when the
domain permits it. Apply the entire operator between the projections.
Inserting a cutoff between factors of a product changes the calculation.

## Declaring trace values

Trace declarations use the same local names as other algebra rules.

~~~julia
@algebra Spin HilbertSpace(:spin; dimension=2) begin
    @observable X Z
    @trace X = 0
    @trace Z = 0
    @trace X * Z = 0
    @products begin
        X * X => 1
        Z * Z => 1
    end
end

a, b = Spin(:a), Spin(:b)
tr(a.Z)                   # 0
tr(a.X * a.X)             # 2
tr(a.Z * a.X)             # 0 by finite cyclicity
ptrace(a.Z + b.Z, b)      # 2 * a.Z
~~~

The `traces` category defaults to an empty tuple.
The [parser](../../src/quantum/formalisms/canonical/algebras/parser.jl)
and hand-built algebras feed the same [compiler](../../src/quantum/formalisms/canonical/algebras/rules.jl).
Prepare a lookup per instance. Rebuild it on rebinding, coefficient
overrides and overlap updates. Keep shared `QExpr` and `QAlgebra`
independent of canonical rule semantics.

- Accept an operator, derived expression or ordered product on the declared
  system and a scalar right side. Reject mismatched systems, kets, bras,
  restricted operators without a justified extension, and conflicting
  duplicate values. Reject concrete contradictions found during reduction.
- Match the **entire** operand under the trace. A rule for `X` cannot
  replace `X` inside `tr(X * A)`. A trace declaration never rewrites
  operator products, ket actions or the operator's generated map.
- Treat a declaration as an assertion of a well-defined ordinary trace
  for that operand. It supplies no dimension, positivity, or trace-class
  evidence for its factors. Avoid exhaustive consistency checks over all
  bases when constructing an algebra.

## One scalar trace evaluator

Keep dimension, domain and trace-existence checks for maps in
[`core/algebra/trace.jl`](../../src/core/algebra/trace.jl). Let the canonical
layer supply prepared declarations, endpoint data and basis actions.
Use the same mathematical prerequisites for both paths. Reducing a
declared quantum trace should require no call to `generate_map`.

1. Validate the endomorphism, pairings and domain. Capture the original
   exposed systems from [the endpoints](../../src/quantum/formalisms/canonical/endpoints.jl)
   before simplifying, splitting sums or eliminating identities. Preserve
   the algebra binding and local relations throughout.
2. Check exact trace declarations and scoped equations. Try ordinary
   algebra simplification and check the reduced operand again. Handle
   finite identities by dimension and rank-one maps by the reversed
   overlap, `tr(u * v') = simplify(v' * u)`. These paths need no
   enumeration. A normalized pure dyad has trace one even on an
   infinite-dimensional Hilbert space.
3. Apply justified scalar extraction, linearity, adjoints and factorization
   over independent systems. An adjoint conjugates the trace. Preserve the
   order of each local word. For finite endomorphisms try cyclic rotations
   at most once each, with a visited set. Never permute arbitrary factors.
   For example, `tr(a.Z * a.Z)` is two even though `tr(a.Z)` is zero.
4. If needed, reuse [diagonal summation](../../src/quantum/formalisms/canonical/representations/trace.jl)
   privately. Inspect complete orthonormal bases from the relevant bound
   algebras. Prefer applicable action rules, skip unknown diagonals and
   try another eligible basis within budget. A concrete answer must be
   independent of declaration order. Sum the diagonal directly. No dense
   matrix, chosen default basis, infinite label expansion or silent cutoff
   is necessary. Keep dependent labels and check the joint enumeration
   limit before constructing states.
5. When evaluation stalls, preserve a single symbolic trace of the
   unresolved operand. A budget limit may leave a valid trace symbolic.
   Invalid endpoints, violated domains and known divergence are errors.
   Guard against re-entering the same trace through simplification.

Use the existing complex scalar `Point` pattern from
[`unit_phase`](../../src/quantum/formalisms/canonical/measurements.jl)
for the unresolved value, with structural arguments and any pending
requirements. Keep the input expression available for substitutions,
scoped equations, display and later evaluation. As a coefficient it has
no exposed systems. Verify scalar arithmetic, equality, hashing, plain
text and centered LaTeX. Core scalar support must load without quantum.

### Spectrum and multiplicity

For a finite-dimensional complex endomorphism, the unresolved scalar has
the spectral form

$$
\operatorname{tr}(A)=
\sum_{\lambda\in\operatorname{Spec}(A)}m_A(\lambda)\lambda .
$$

Here $m_A$ is the algebraic multiplicity. The identity on a qubit has
one distinct eigenvalue and contributes $2\cdot1$. This identity also
holds for defective matrices, whose eigenspaces can have smaller
dimension than the corresponding algebraic multiplicities. A complete
finite eigenbasis accounts for multiplicity by summing once per basis
label. A declared [eigenfamily](state_families.md) alone does not prove
completeness. `Spec(A)` records the operator for symbolic work without
constructing or diagonalizing a matrix.

When finite dimension is unknown, keep the ordinary trace notation and
any unresolved existence conditions. A continuous spectrum does not
in general supply a discrete sum.

### Existence and density checks

Use finite dimension, a complete finite basis, a verified finite-rank
formula or an explicit trace assertion as appropriate. In unknown or
infinite dimension leave existence pending unless justified. A formal
trace is never evidence of convergence. A known infinite identity
diverges. Do not split a difference into divergent traces, infer a
product's trace from a zero factor trace on the same system, or apply
cyclicity to unbounded oscillator products. General trace-class analysis
remains [later core work](roadmap.md#g-mathematical-infrastructure).

Make [density validation](../../src/quantum/formalisms/canonical/states/density.jl)
call the same evaluator. Preserve the independent positivity check,
including concrete negative diagonal witnesses when available. A trace
declaration of one alone cannot establish positivity. Report unknown
positivity, weight signs, existence and trace-one conditions through
scoped relations without duplicates. Reject contradictions. Require all
pending conditions to be discharged before returning the operator.

## Subsystem reduction

Resolve each selector to its physical space. Accept an algebra instance
or its underlying space. Reject duplicate or absent systems. An empty
tuple returns the validated operand. Tracing all systems delegates to
`tr`. A proper reduction returns a canonical operator on exactly the
remaining systems, including when the coefficient is zero.

Use [local word grouping](../../src/quantum/formalisms/canonical/simplification/joint.jl)
and the same scalar evaluator for each traced word. Multiply the resulting
scalars into the retained words. Keep each surviving system's algebra
and pairing. The original expression fixes the common support of every
summand. For operators on distinct systems,

$$
\operatorname{Tr}_b(A_a+B_b)
 = d_b A_a + \operatorname{tr}(B_b) I_a .
$$

Here $d_b$ is the trace of the identity on $b$. Preserve that trace
symbolically if its value is unknown. A standalone `a.Z` has no system
`b`. To include that spectator, supply an explicit identity on `b`.
An already contracted overlap on `b` contributes a scalar, never an
extra identity. No global factor ordering or generated tensor map is
required.

For a superposition, expand the dyad within budget, retaining every
cross term. On a product dyad the contraction is

$$
\operatorname{Tr}_b\bigl(|u\rangle\langle v| \otimes
|s\rangle\langle t|\bigr)
= \langle t|s\rangle |u\rangle\langle v|.
$$

Keep an unevaluated reduction with the correct remaining endpoints if
factorization or safe expansion is unavailable. Never return a subset
of the terms. A later reduction over disjoint systems should agree with
one call over their union.

## Regression checks

1. **D1 revision, trace.** Check symbolic scalar handling, prepared
   declarations and basis-free evaluation.
   Test an algebra with no basis, reused instances, composites, cyclic
   order, symbolic coefficients, declared adjoints and invalid rules.
   Cross-check two complete bases in both declaration orders, a dependent
   angular momentum basis, a rank-one map and an infinite charge cutoff.
   Verify declared traces still evaluate with zero enumeration budget.
2. **D1 revision, migration.** Route density checks through `tr`.
   [Verify removal of the old quantum signatures](../../test/quantum/canonical/finite_trace.jl).
   Keep core map tests isolated. Check unknown operators, symbolic mixtures,
   normalized kets, positive trace-two operators and trace-one operators
   with a negative eigenvalue. Keep the guide at its existing milestone.
3. **D2, `ptrace`.** Test product words, implicit identities, zero
   results, empty and full selections, repeated and invalid selectors,
   complex overlaps, factor-order independence and successive reductions.
   Compare with small explicit matrices. A Bell pair must give $I/2$ on
   either qubit. Also trace a product superposition whose off-diagonal
   terms survive, since the Bell marginal alone cannot detect accidental
   deletion of all cross terms. Check trace preservation and agreement
   of local and reduced expectations in a short `bell_reduction.ipynb`.
4. **Regression.** Run the package suite, method ambiguity check, fresh
   notebook kernels and documentation build. Recheck the existing joint
   measurement benchmark and verify trace declarations skip enumeration.
