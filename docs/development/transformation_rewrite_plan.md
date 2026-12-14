# Explicit transformation rewrites and family separation

Implemented local slice, 2026-12-10. The explicit generator rewrite preserves
the existing basis shorthand. The first geometric client is the
[Cartesian–spherical coordinate plan](target_space_coordinates_plan.md).
See the [public guide](../src/coordinate_transformations.md) for the API and
its limits.

The assignment-first follow-up provides `CoordinateRewrite`,
`differential_operators`, and scalar operator application with no
user-supplied representation. `ChartRewrite` remains a separate action
for objects that already have a patch, measure, and section pairing.

## Separate oscillator structure from configuration geometry

The [canonical algebra](../../src/families/canonical/algebra.jl) currently
declares `a, adag, n, x, p` together. Its [family factory](../../src/families/canonical/states.jl)
declares number, coherent, position and momentum states together, and
[`ContinuousSpace`](../../src/spaces/primitive.jl) defaults to that algebra.
The legacy `x,p` there are dimensionless canonical quadratures, not
automatically physical position and differential momentum in any geometry.
The existing `boson_algebra()` provides ladder algebra without that full
family factory.

| Ownership | Proposed contract |
| --- | --- |
| Bosonic/oscillator family | Ladder operators and labeled modes where supported, number/occupation and coherent states, and dimensionless quadratures of a chosen oscillator mode. No dependence on a configuration chart. |
| Continuous configuration family | A configuration geometry and scalar wavefunction sections, with declared charts, metric and measure where needed. Coordinate multiplication and differential momentum are explicit realizations with stated measure/domain and units. Position and momentum eigenfamilies only where the label and normalization conventions are supplied. No inferred oscillator. |
| Compatibility facade | Keep `canonical_algebra()`, existing `ContinuousSpace` defaults, state factories, generator names, overlaps, and basis rewrite behavior during migration. Preserve signatures, dispatch and normalization, with modern constructors opting into standalone capabilities. Do not silently change the meaning of old expressions or switch defaults as part of this work. |

A multidimensional configuration space is one geometry with its own identity
and charts. Cartesian coordinates do not imply a tensor product of Hilbert
spaces or independent oscillators. Bosonic mode labels are not geometric
coordinate labels. Supply a Cartesian factorization only
when explicitly declared and checked, including the product measure and any
state-space realization claimed by the adapter.

An optional oscillator–configuration bridge declares the oscillator mode and
the physical Cartesian pair, with compatible units and positive
$m,\omega,\hbar$. For one pair its generator formulas are
$a=\sqrt{m\omega/(2\hbar)}\,x+i\,p/\sqrt{2m\hbar\omega}$ and the same
formula with the minus sign for $a^\dagger$. Equivalently, the dimensionless
quadratures are $X=\sqrt{m\omega/\hbar}\,x$ and
$P=p/\sqrt{m\hbar\omega}$. Verify both formulas and the CCR in the declared
representation without claiming a Hilbert-space identification from the
generator formulas alone. Reject missing unit conventions or mode
identification. There is no distinguished $m,\omega$, complex structure or
choice of annihilation operator for a generic configuration space. In
particular, choosing spherical coordinates for hydrogen does not select an
oscillator or quantize a classical Hamiltonian. For the configuration family
start with explicit Cartesian CCR $[x_i,p_j]=i\hbar\delta_{ij}$ on a declared
test-function domain in the flat measure. Do not copy that differential
realization unchanged into arbitrary weighted coordinates or infer
self-adjointness from the formal commutator.

## One entry point, distinct actions

Keep `rewrite(expr; basis=:quadrature, space=...)` as the shorthand for
optional generator substitutions in a selected algebra representation.
Historical targets still accept no-ops. Custom targets require recognition by
a selected algebra, and the space selector matches by identity. Preserve
`to_ladder` and `to_quadrature` and their explicit distribution option.
Propose `rewrite(expr; transformation=change)` for a directionally specified
change with checked source/target identities and action capabilities. Require
exactly one selector. Initially `space` is available only with `basis`.
Explicit changes declare their own source. Reuse the public spelling and
traversal contract, not one formula for all actions.

| Action | Direction and meaning |
| --- | --- |
| Generator substitution | Apply declared generator images. The current shorthand is same-signature and leaves unrelated generators unchanged. Cross-representation substitution needs an explicit supported endpoint/realization contract. It is not state transport. |
| Coordinate scalar pullback | Given $F\colon q\to x$, transport a scalar expression in $x$ to $f\circ F$ in $q$. It reverses the chart arrow. This does not act by Hilbert adjoint. |
| Scalar section/state transport | Use $U\colon H_x\to H_q$ on supported representatives, with pullback and a measure-dependent weight determined by the declared convention. A bare scalar coefficient has no wavefunction weight. |
| Operator transport | Use $A_q=UA_xU^{-1}$ with an explicit inverse on the relevant common domain. Re-express as a local differential action only when supported. `M_f` becomes `M_(f ∘ F)`, including when the section transport uses a flat-measure weight. |
| Hilbert basis change | A separate adapter for an explicitly supplied realization. A future finite adapter could use checked maps and Gram/duality data. This is neither a generator basis rewrite nor a chart change. |

Map endpoints use existing exact identity and context checks, not matching
names. The rewrite data must say which actions it supports and carry relevant
units, patch conditions, measure and operator domain. Keep results as ordinary
scalar expressions, `QExpr` or supported local section representatives with
explicit representation metadata; do not add a general expression hierarchy.
Composition is opt-in with matching intermediate endpoints and compatible
conditions/overlap. An explicitly composed change may be evaluated as stages,
each with a single-pass guarantee, unless a tested fused action is provided.
A forward substitution need not have an inverse. Do not infer an inverse from
a dagger, infer a dagger from a geometric pullback, or identify either with
a change of Hilbert basis automatically.

## Traversal, binders and differential action

The [basis implementation](../../src/operations/basis_rewriting.jl) already
uses `replace_once` and validates same-signature images. Ordinary
[`substitute`](../../src/operations/substitution.jl) protects typed endpoints
and uses [bound substitution](../../src/indices/substitution.jl) for capture
avoidance. Reuse those invariants and helpers where their contracts match.
Do not relax same-signature substitution to implement chart transport.
Introduce a dedicated, context-aware transformation action for cases that
change representation carriers.

- Visit original nodes once per action and scope. A whole-node image wins over
  descent, and replacements are not fed back through the rewrite. Rebuild
  through existing constructors, with no extra `simplify`, `expand` or
  factoring pass. Chain and Leibniz rules, Jacobians, and inverse weights are
  part of specific semantic actions, not hidden post-processing.
- Choose the root action before descent. For a state, evaluate one $U$
  on its original representative, with a single outer wavefunction weight
  if requested. For an operator, choose one of two equivalent paths for the
  whole root. Either construct the formal $UAU^{-1}$ once or emit the
  transported operator through its action on target test sections. In the
  latter path traverse the original ordered operator tree, sending
  multipliers to pullback and coordinate derivatives to their chain-rule
  actions (including weight derivatives where required). Compose these
  images in the original order. Do not add an outer conjugation to the
  result or also conjugate arithmetic and composition children. Keep local
  coordinate-dependent multipliers distinct from the central scalars of the
  typed-map context. Truly independent scalars are unchanged.
  For example, with $J=\partial x/\partial q$ and $U=M_sF^*$, the image of
  $\partial_{x^j}$ acts on a target test function $v$ as
  $s\sum_i(J^{-1})^i{}_j\,\partial_{q^i}(s^{-1}v)$. Use $s=1$ for
  the scalar pullback with transformed measure. The derivative of $s^{-1}$
  for flat measure belongs to this action, not to a second application of $U$.
- Carry a scoped environment for free coordinates, bound coordinates, chart,
  role and measure. For a supported full-dimensional chart integral, change
  its binder, range/domain, measure and body together. Allocate fresh
  target binders first and then pull back the original body once in that
  environment. For example
  $\int_{F(D)} f(x)\,dx$ becomes
  $\int_D f(F(q))|\det DF(q)|\,dq$. If the measure already includes the
  pushed coordinate density, use it once rather than attaching another
  Jacobian. A scalar integrand with no section role gets no $U$ weight.
  Nested local or unrelated binders shadow matching names; alpha-renaming
  must not capture free coordinates in replacements. A derivative index or
  variable in a differential action is not a scalar occurrence to replace
  naively with a coordinate formula. Partial, non-chart, or unmatched
  integration measures are not covered by the full-dimensional rule.
- Validate the complete selected scope and the output endpoints. For an
  unsupported required operator, derivative, binder, density or endpoint,
  reject with a specific reason or preserve the whole action formally with
  typed transformation metadata in an ordinary expression. The first
  implementation may just reject. Never return a partly converted
  expression mixing incompatible carriers. This is separate from the
  historical shorthand's intentional same-carrier partial substitution.

## Stages and acceptance gates

- [x] First slice. Freeze characterization tests for the existing shorthand
  and introduce explicit `transformation=` for one same-signature generator
  map, with checked source/target and target selection. Test parity with
  `:quadrature`, an image that is also an original match key, nested
  products/powers, unrelated spaces, wrong signatures and no extra expansion
  or simplification. Test missing or conflicting selectors, `space` with an
  explicit transformation, and unchanged legacy aliases and custom targets.
  Reject unimplemented transformation actions.
- [x] Extract oscillator and configuration family hooks behind the legacy
  facade, with independent opt-in constructors. Cover occupation/coherent
  normalization and ladder solver regressions, legacy one-dimensional
  position/momentum states, and a multidimensional single configuration
  model with no inferred modes or tensor factors. Add a one-pair unitful
  oscillator bridge with round-trip/CCR tests and explicit failure cases.
- [x] Add the chart transition and scalar pullback from the linked coordinate
  plan. Test directed endpoint identities, distinct charts of one base,
  explicit composition, overlap/inverse conditions, scalar coefficients,
  untouched time and rejection of invalid or unmatched chart domains.
- [x] Add local section, differential and binder transport before hydrogen
  closure. Test weighted and flat-measure norms, an ordered multiplier and
  derivative product, intertwining on independent test functions, and
  nonconstant Jacobian/weight terms exactly once. Test capture avoidance
  with shadowed coordinate names and free parameters, integration domain
  and measure transport, wrong endpoints, unresolved assumptions and
  all-or-nothing unsupported actions. Then run the hydrogen example and
  existing regression suite.
- [x] Document the supported signatures, assumptions and failure modes.
  Defer generic Hilbert basis changes, automatic operator-domain proofs,
  global atlas transitions, unrestricted operator function transports and
  general mixed-scope symbolic integrations to follow-up work.

Keep the rewrite contract with the existing operations layer, family hooks
with their respective families, and chart/section actions in geometry and
representations. Candidate locations and names are design guidance, not
new public API promises.
