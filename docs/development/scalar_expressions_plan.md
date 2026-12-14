# Scalar quantum expressions and explicit collapse

**2026-12-10 · implementation plan.** This takes priority over the broader
[reorganization plan](reorganization_plan.md). Baseline before this change:
1,876 assertions in 70 testsets, 11 standalone examples and 71 notebook code
cells. Do not move unrelated subsystems as part of this work.

## Contract

- A legacy full contraction `a' * b`, `overlap(a,b)`, and a symbolic `tr(A)`
  produce `QExpr` with empty input/output `Signature()`. They retain their
  operands even if a declared rule could evaluate the result. A typed scalar
  is a map from `tensorunit(context)` to itself, not every endomorphism and
  not a legacy empty signature. Explicit finite APIs keep their model and
  endpoint checks; concrete `finite_*` computations remain numerical internals.
- Ordinary numbers and Symbolics scalars are still legal coefficients. Legacy
  scalar quantum factors are central in legacy products, with canonical
  factor placement and ordinary numeric scale collection. Do not silently
  mix typed and legacy scalar expressions or transport across map contexts.
  A unit map acts on a typed map by its declared tensor context, not by
  pretending it is a number.
- `simplify` applies explicitly declared normalization/orthogonality and
  sesquilinearity to contraction nodes, returning scalar quantum constants
  where appropriate. Scale factors on the bra are conjugated. It does not
  distribute general operator products or powers; that remains `expand`.
  Constructor, `rewrite`, and `substitute` reconstruction stay one-pass and
  do not silently call `simplify` or `collapse_scalars`.
- `collapse_scalars(expr; reduce=true, limits...)` is the explicit boundary
  to ordinary numbers/Symbolics. With reduction it uses the same bounded
  quantum rules as `simplify`; `reduce=false` only converts. Non-scalar
  expression conversion preserves its endpoints and lowers scalar factors
  without evaluating unrelated operators. A converted scalar can be passed
  directly to Symbolics. Reapplying the conversion is idempotent.
- Unresolved overlap/trace/bound terms lower through package-owned symbolic
  function calls. An overlap keeps its full ordered ket `QExpr` arguments,
  including identity, signatures, normalization, labels, family, and binding
  semantics. Its conventional display is `𝕆(bra labels | ket labels)` or
  LaTeX `\mathbb{O}`. Atomic label lists are display only; composite operands
  get a grouped fallback. No string or metadata-only identity, and no
  implicit tensor factorization of multi-label families. Conjugation swaps
  overlap arguments. Existing discrete/continuous delta functions are used
  when declared overlap formulas reduce to them.
- Completeness is scoped and explicit. A small completeness descriptor
  identifies the family, full counting domain or continuous measure, and
  target identity. Only an exact matching bound resolution `Σᵢ |i⟩⟨i|`
  or its explicitly supported continuous counterpart may reduce. Ordinary
  sums stay formal unless explicitly finitely expanded, even for normalized
  orthogonal labels. Reject partial declared ranges when finite ambient
  dimension proves they are partial, as well as unsupported multi-coordinate
  or degenerate binders. Do not infer completeness from orthogonality or from
  ambient dimension. No general continuum integration or implicit projection.

## Checkpoints

1. Add scalar nodes, explicit signature predicates, expression reconstruction,
   display, adjoint, central factor placement, overlap and trace entry points.
   Preserve legacy and typed non-scalar endpoints and ordinary coefficient
   behavior. Characterize each previously immediate evaluation intentionally.
2. Add bounded contraction reduction, explicit scoped resolution rules,
   binder substitution/reconstruction and finite expansion. Verify the
   superposition and indexed-bra examples and refusal of unproven completeness.
3. Add scalar collapse with typed/legacy checks, native Scalar/Symbolics bridge,
   structured display and evaluation boundaries in finite representation,
   assumptions, expectation consumers, and series. Test native scalar inputs,
   idempotence, explicit symbolic projections and resource limits.
4. Update examples, existing expectations in tests, docs and notebook examples
   to make the boundary visible. Preserve the notebook's user sources and
   aligned helper; add a dedicated demonstration. Run the complete test and
   example suites, execute all notebook cells, validate LaTeX and Markdown
   with KaTeX and XeLaTeX, and record exact counts.

## Compatibility and limits

Existing code that assumed `overlap` or `tr` immediately returned a native
number or `Complex{Num}` should explicitly use `collapse_scalars`. Typed unit
map arithmetic remains contextual, and finite matrix APIs that compute
concrete model values still have explicit conversion/validation boundaries.
Keep the package UUID, public operator factories and one-pass
`rewrite`/`substitute`; do not resurrect `normalform`. Do not infer new state
representations, distribution identities or generic expectation formulas.
