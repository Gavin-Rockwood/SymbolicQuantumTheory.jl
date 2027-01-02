# Basis-independent traces and subsystem reductions

See [traces and density operators](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/finite_trace.ipynb)
and [reducing a Bell pair](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb) for the
quantum API. See [formal map traces](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/core_trace.ipynb)
for calculations on linear maps without a quantum formalism.

## Core and quantum dispatch

Core defines [trace operations on maps](../../src/core/algebra/trace.jl).
They require a linear endomorphism on the whole space.

| Core call | Result |
| --- | --- |
| `tr(M)` | A formal scalar `Point` in the chosen field, even in finite dimension. |
| `tr(M, vectors)` | A finite calculation given a complete orthonormal basis and the required evidence. |
| `ptrace(M, keys)` | An endomorphism on the remaining indexed tensor, with its keys intact. |

For a partial trace, use a key or tuple of distinct keys. An empty
selection leaves the map unchanged. Selecting all keys gives `tr(M)`.
Finite-dimensional factors establish existence of the contraction
over those factors. Use `domain_conditions` to inspect pending
requirements when existence is unknown.

The [shared quantum layer](../../src/quantum/expressions/qexpr.jl)
defines the interface on `QExpr{F}`. Each formalism implements its
own methods. The [execution contract](formalisms.md#quantum-execution-contract)
keeps ordinary quantum calculations on their expressions. A caller
can explicitly request the formal map trace with `tr(generate_map(A))`.

## Public API

| Call | Result |
| --- | --- |
| `tr(A)` | The value of an exact `@trace` rule or the symbolic diagonal sum itself. |
| `simplify(tr(A))` | Apply algebraic trace identities to a held trace without enumerating a basis. |
| `expand(tr(A))` | Materialize a held sum over a finite basis. Unknown and infinite domains stay symbolic. |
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
    @hermitian X Z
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
simplify(tr(a.X * a.X))   # 2
simplify(tr(a.Z * a.X))   # 0 by finite cyclicity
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

## Symbolic sums and free indices

Use `sum(expr, index, domain)` with a Symbolics variable as the index.
For example, `sum(z(i)' * z(j), i, :I)` binds `i` over an abstract index
set and leaves `j` free. The expression is built once. The sum uses a
private variable so a later substitution introducing a free `i` cannot
capture it. The callback form `sum(i -> z(i)' * z(j), :i, :I)` uses
the same representation. Only `expand` lists the terms of a finite domain.

The family, system and argument position give a label its meaning.
The binder determines which occurrences vary together, including any
occurrences in scalar weights. In `jm(j, m)` the first and second slots
carry different labels. Binding `m` leaves `j` free. In `a.z(i) * b.z(i)`
the repeated variable intentionally selects the same label on two
independent systems. Equal numeric labels alone establish no overlap
law between different families or systems.

For example, let `state(j, m)` be an orthonormal basis indexed by two
integers. Then `simplify(sum(state(j, m)' * state(k, 2), m, ℤ))` gives
`delta(j, k)`. The sum eliminates the second coordinate and keeps the
condition on the first. A target that itself depends on `m` needs its
own analysis and stays symbolic.

For an orthonormal family, `simplify(z(i)' * z(j))` gives `delta(i, j)`.
The labels are symbolic variables. Different variable names leave their
equality undecided. `free_indices` finds unbound indices in state labels,
deltas and domains. Renaming the displayed binder preserves those indices.
For a domain $D$ without duplicates,

$$
\sum_{i\in D} f(i)\delta_{ij} = f(j) \quad (j\in D).
$$

For a known label outside the domain this sum vanishes. If membership
is undecided, preserve the sum. A scoped `Assumption(j, IndexMembership(D))`
can supply membership. See [the example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/identity_resolution.ipynb).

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
2. Return the value of an exact trace declaration. Otherwise return
   [the held sum](../../src/quantum/formalisms/canonical/representations/trace_sum.jl)
   $\sum_{i\in\mathcal I}\langle i|A|i\rangle$. Prefer a complete
   orthonormal basis with a relevant eigenvalue or action rule. An
   abstract orthonormal basis and its index set suffice when none is
   declared. Choose a basis per system and keep dependent labels.
3. On `simplify`, check scoped equations and ordinary product rules.
   Handle finite identities by dimension and rank-one maps by the reversed
   overlap, `simplify(tr(u * v')) == simplify(v' * u)`. These paths need no
   enumeration. A normalized pure dyad has trace one even on an
   infinite-dimensional Hilbert space.
4. Apply justified scalar extraction, linearity, adjoints and factorization
   over independent systems. An adjoint conjugates the trace. Preserve the
   order of each local word. For finite endomorphisms try cyclic rotations
   at most once each, with a visited set. Never permute arbitrary factors.
   For example, `simplify(tr(a.Z * a.Z))` is two even though `tr(a.Z)` is zero.
5. On `expand` use the same label controls as other symbolic sums.
   Form one diagonal element per state. Keep the entire product
   between the bra and ket. `simplify(expand(tr(A)))` then applies the
   algebra to each summand.
6. When evaluation stalls, preserve a single symbolic trace of the
   unresolved operand. A budget limit may leave a valid trace symbolic.
   Invalid endpoints, violated domains and known divergence are errors.
   Guard against re-entering the same trace through simplification.

Use the same binder as `sum(expr, index, domain)` so `free_indices`,
`rename_index` and `expand` work directly on the result. Keep the
operand and any pending existence conditions with the summand for
substitution, scoped equations and later simplification. Convert the
sum to a scalar coefficient only when arithmetic needs one. As a
coefficient it has no exposed systems. Verify scalar arithmetic,
equality, hashing, plain text and centered LaTeX. Core scalar support
must load without quantum.

### Contraction using basis actions and overlaps

An undeclared `tr(A)` still constructs a symbolic sum. For a rank-one
term, `simplify` can close the trace using the same
[local actions and overlaps](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
as `expectation`. For example, when the products are defined and the
maps are bounded,

$$
\operatorname{tr}(L |u\rangle\langle v| R)
= \langle v| R L |u\rangle .
$$

The order of $R L$ matters. This calculation needs no basis enumeration.
For `ptrace`, close only the paths on the selected systems and keep the
other factors in their original local order. In a superposition, include
cross terms and conjugate the coefficients from the bra.

Use the direct calculation only when the expression and local rules
justify it. If a required action or overlap is unresolved, let the
existing evaluator handle the whole expression. Preserve term limits,
scoped equations and domain checks.

The [Bell reduction benchmark](../../benchmark/bell_reduction.jl) runs
the original notebook cell, including its matrix and trace assertions.
On Julia 1.13.2 with default optimization, the median of three warm runs
fell from 253.47 ms to 2.52 ms. Allocations fell from 227,354,296 bytes
to 1,106,616 bytes. The first execution after state preparation took
3.18 seconds, of which Julia attributed 99.7% to compilation. These are
local measurements. Use the exact results and the direct contraction
tests as the correctness checks.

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

When finite dimension is unknown, the diagonal sum can still be written.
Keep any unresolved existence conditions. A continuous spectrum does
not in general supply a discrete sum of eigenvalues.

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
   Run `julia --project=. benchmark/bell_reduction.jl` to time the
   [Bell reduction notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb) cell.
   The [benchmark](../../benchmark/bell_reduction.jl) reports compilation,
   warm allocations and separate timings for expansion, construction
   of the symbolic trace and simplification.
