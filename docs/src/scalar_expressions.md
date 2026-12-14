# Scalar quantum expressions

`ψ' * φ`, `overlap(ψ,φ)`, and `tr(A)` stay as quantum expressions, even when a
rule could determine the scalar. Legacy scalars have empty input and output
signatures. A typed scalar is an endomorphism of its context's tensor unit, not
an arbitrary endomorphism. Ordinary numbers and Symbolics expressions continue
to serve as coefficients.

```julia
H = HilbertSpace(:H; dimension=2)
ψ, φ = ket(:ψ,H), ket(:φ,H)
z = (ψ + φ)' * (ψ + φ)
simplify(z)                   # 2 + ⟨ψ|φ⟩ + ⟨φ|ψ⟩, in structural term order
collapse_scalars(ψ' * ψ)      # 1
QuantumDisplay(collapse_scalars(z))  # 2 + 𝕆(ψ | φ) + 𝕆(φ | ψ)
```

`simplify` distributes the four contractions sesquilinearly and uses rules that
are actually declared. Without declared normalization all four overlaps stay.
This is local to contractions; generic operator products and powers of sums
are still not distributed by `simplify`. An empty-boundary scalar unit displays
as `1`; a nonempty-space operator identity still displays as `𝕀`.

`collapse_scalars(expr; reduce=true)` lowers scalar quantum expressions to
ordinary numbers or Symbolics scalars. It uses the contraction, trace and
explicit completeness rules under a shared work budget. It does not run
general operator simplification. With `reduce=false` even a known overlap is
lowered as a formal call. On a non-scalar expression it lowers central factors
without changing the input/output spaces. On a native scalar it is idempotent.

Unresolved overlaps retain complete ordered state operands in their native
symbolic call. `𝕆` lists the labels for atomic families, not a claimed tensor
factorization. Symbolics can print the real and imaginary components of native
complex expressions separately. `QuantumDisplay` reassembles intact overlaps
and simple sums whose projections pair exactly. Weighted or mixed scalar
arithmetic and explicitly requested projections can keep native formatting.

For typed maps, `a' * b` composes the maps in their common context. A formal
endomorphism of the tensor unit collapses to a symbolic scalar containing the
whole map when it has not been evaluated in a model. Use `overlap(a,b; model=m)`
for the explicit finite pairing rather than assuming an arbitrary unit map is
an overlap.

Use the ordinary Symbolics boundary for nonlinear native scalar functions
such as `sqrt(collapse_scalars(z))`, or for division by another symbolic
scalar. Quantum expressions still support ordered products, integer powers,
formal exponentials, and division by a native scalar coefficient. This does
not register arbitrary scalar functions on `QExpr`.

## Indexed states and completeness

`bound_sum(i, (ket(f,indexvalue(i))' * ψ) * φ')` stays a bra. It is not an
identity resolution because it lacks the matching `|i⟩` factor. Use
`expand_finite` to enumerate a counting measure while keeping binder scope and
labels intact.

For an actual complete basis, opt in with `complete_basis(f,i.measure)` and
pass it as `complete=` to `bound_sum` or `bound_integral` of the exact
`ket(f,indexvalue(i)) * ket(f,indexvalue(i))'` body. This asserts completeness
for the named family and full domain. It does not infer it from orthogonality.
Finite counting declarations reject a range proven incomplete by the ambient
dimension. Continuous declarations require the family's exact delta measure.
This supports a one-coordinate full identity only. Partial projectors,
multiple bound coordinates, and general continuum integration are not
implemented by this declaration.

Code that previously compared an overlap, expectation, or trace directly with
a native value should compare `collapse_scalars(expr)` instead. Native scalar
arithmetic and public Symbolics integration do not require a new scalar type.
