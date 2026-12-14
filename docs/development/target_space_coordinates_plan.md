# Target-space coordinate changes

Implemented local slice, 2026-12-10. The first end-to-end deliverable is a
local representation change for an already specified hydrogen Hamiltonian,
from Cartesian to spherical coordinates. It is not a quantization procedure.
See the [public guide](../src/coordinate_transformations.md) for runnable
entry points. The phase checklists record the bounded implementation.

The hydrogen notebook now uses the simpler assignment-first route.
`CoordinateRewrite` generates scalar and ordered differential substitutions
without constructing the measured carriers in the original phases below.
Those phases record the separate measured-section capability. The notebook
asks for the metric and volume density only when using their formulas.

The [family separation and transformation rewrite plan](transformation_rewrite_plan.md)
specifies the proposed shared entry point, distinct transformation actions
and compatibility contract. This document specifies its first chart client.

## Geometry and scope

Time $t$ is an unchanged independent variable. Let $M$ be the physical
configuration space of relative positions, with a declared Euclidean metric.
Cartesian and spherical charts are two descriptions of an open subset of the
same $M$, not two physical spaces. When describing trajectories as sections
of `T × M → T`, the change of target coordinates covers `id_T` and preserves
each physical position. It changes the coordinate description of the section,
not the section itself. A wavefunction at time $t$ is instead a section of a
trivial complex line over $M$, with time permitted as an untouched parameter.
This first slice uses time-independent spatial chart changes only.

The current [affine adapter](../../src/geometry/affine/coordinates.jl) uses
`AffineChart(PolynomialRing)` and a `CoordinateMap` backed by a `RingMap`.
These are rational polynomial coordinate-ring operations, not smooth charts,
and do not provide branches or trigonometric substitution. Reuse the typed
endpoint, composition and contravariant `pullback` conventions, not the
polynomial types or their implementation. A pullback is not a dagger.

The current [base types](../../src/geometry/bases.jl) distinguish declaration
identity from labels. `ContinuousBase` can declare a dimension, but its checked
`:real` domain is a real line, and `BaseMap` supports only identities on
continuous sources. Add a local smooth chart/overlap capability without
reinterpreting these contracts. The current [measure layer](../../src/geometry/measures.jl)
has named continuous specifications and a built-in Lebesgue convention only
for the real line. Add explicit local densities rather than treating the name
of a measure as its Jacobian. The [section representation](../../src/representations/sections/operators.jl)
has executable point values and maps for finite numeric `SectionData` only.
Use a distinct local symbolic representative tied to a section model. Do not
add point evaluation of arbitrary $L^2$ equivalence classes or change finite
section behavior.

## Staged work and acceptance

### 0. Settle the representation contract

- [x] Specify how to identify the physical configuration base, a chart and
  its coordinate symbols, a restricted overlap, the physical scalar section
  model, and chart-specific representation endpoints. The implementation keeps
  one physical base and one underlying section model, with explicit
  chart/overlap and measure tags on distinct typed representation carriers.
  Confirm how to key these carriers with the existing typed-map kernel before
  choosing exports. Matching names or dimensions must not identify unrelated
  bases, overlaps or carriers.
- [x] Record exact map directions, the minimal symbolic expression and domain
  vocabulary, and the difference between checked identities, explicit
  conditional witnesses and unsupported claims. Decide how assumptions
  propagate through restriction, composition and operator application. Add
  contract examples and failure cases before implementing broad public APIs.

### 1. Local smooth charts and target coordinate changes

- [x] Add local charts and smooth coordinate transitions on a declared shared
  configuration base, starting with open patches of Euclidean three-space.
  Require source and target overlaps, coordinate dimensions, real coordinate
  symbols and branch information. A local invertible transition needs an
  explicit inverse witness on the same overlap, including both compositions
  and a nonsingular Jacobian. Check exact identities where supported. Keep
  accepted assumptions explicit and conditional, reject contradictions, and
  refuse inverse-dependent operations if obligations are unresolved and
  unwitnessed. Numerical samples check implementation, not symbolic inverses.
- [x] For $F\colon q\mapsto x$, implement scalar pullback $F^*f=f\circ F$
  from Cartesian expressions to spherical ones and verify identity, reversed
  composition and both inverse round trips on the overlap. Use a controlled,
  simultaneous substitution of scoped coordinates. Leave $t$ and unrelated
  symbols untouched. Reject wrong dimensions, unrelated bases, nonmatching
  overlap composition, out-of-patch values and invalid or missing inverse
  data.
- [x] Use $q=(r,\theta,\phi)$ with $r>0$, $0<\theta<\pi$ and an
  explicit azimuth branch, for example $-\pi<\phi<\pi$. Then $F(q)$
  is $(r\sin\theta\cos\phi,r\sin\theta\sin\phi,r\cos\theta)$.
  The inverse uses $r=\sqrt{x^2+y^2+z^2}$,
  `atan2(√(x²+y²), z)` and `atan2(y,x)`, with domains tied to that branch.
  The two chart restrictions describe the same physical patch. The branch
  cut, polar axis and origin are not points of this chart. The punctured
  physical space is not globally one spherical chart. Test valid points in
  multiple quadrants and rejected points on each excluded locus.

### 2. Metric, measure and local section transport

- [x] For $J=\partial x/\partial q$, compute $g_q=J^Tg_xJ$ and the
  measure density from the absolute Jacobian. With Cartesian Euclidean
  metric and volume, verify $g_q=\operatorname{diag}(1,r^2,r^2\sin^2\theta)$
  and $w=\sqrt{\det g_q}=|\det J|=r^2\sin\theta$ on the declared branch.
  Test a chart transition of negative orientation so signed determinant
  cannot stand in for a positive density.
- [x] Define the typed pullback of a scalar local representative,
  $U\psi=\psi\circ F$, from the Cartesian carrier to the spherical carrier
  with measure $w\,dq$. Verify the local integrand identity and change of
  variables
  $\int_{F(D)}|\psi(x)|^2\,dx=\int_D|(U\psi)(q)|^2w(q)\,dq$
  for a common patch $D$, with an independent reference example. State the
  assumptions behind the pairing identity. It is not proof of arbitrary
  Hilbert completion or operator domains.
- [x] Keep the optional flat chart measure representation explicit. There
  $U_{\mathrm{flat}}\psi=\sqrt w\,(\psi\circ F)$ has measure $dq$
  and its inverse includes the inverse weight. Test round trips and the
  norm density identity in both conventions, and reject mismatched weights
  or carriers. The inverse section map comes from this explicit transport
  contract. No automatic adjoint on a geometric transition is needed.

### 3. Differential action and typed operator transport

- [x] Represent the minimal local differential actions on smooth scalar
  representatives with matching chart and domain metadata. Start with
  scalar multiplication, coordinate derivatives, sums and ordered
  composition. Reuse ordinary typed expression composition rather than
  introducing a second general operator algebra. Implement Leibniz and chain
  rules in the local action/transport path, with explicit symbol and
  regularity assumptions. Never treat a multiplier and derivative as
  commuting. Preserve unrelated grouping and existing simplification
  semantics. Unsupported actions must remain formal or fail explicitly
  rather than silently transform into a different operator.
- [x] For $A_x$ on the Cartesian carrier, define $A_q=UA_xU^{-1}$
  with a checked representation/domain match. Verify
  $A_q(U\psi)=U(A_x\psi)$ on smooth test representatives, for example
  functions compactly supported in the physical overlap. Verify transport
  of a noncommuting product of a coordinate derivative and a nonconstant
  multiplier. On the weighted carrier, the Laplace–Beltrami operator is
  $\Delta_g f=w^{-1}\partial_i(wg^{ij}\partial_j f)$. Test the kinetic
  operator both against this expression and by differentiating independent
  Cartesian test functions, not just by comparing two outputs from one
  rewrite path. For flat measure, conjugate again by multiplication by
  $\sqrt w$; the weighted differential expression cannot be reused
  unchanged. This is transport of an existing operator, not a
  $p\mapsto -i\hbar\partial$ substitution in a classical expression.

### 4. Hydrogen example and closure

- [x] Supply a standalone example for spinless, nonrelativistic hydrogen
  after separation of the center of mass. Take
  $H_x=-\hbar^2\Delta_x/(2\mu)-\kappa/|x|$, with reduced mass
  $\mu=m_em_p/(m_e+m_p)$ and positive Coulomb coupling $\kappa$
  (in SI, $\kappa=e^2/(4\pi\epsilon_0)$). Verify the potential becomes
  $-\kappa/r$ and the weighted Laplacian becomes
  $r^{-2}\partial_r(r^2\partial_r)+r^{-2}\Delta_{S^2}$, where
  $\Delta_{S^2}=(\sin\theta)^{-1}\,\partial_\theta(\sin\theta\,\partial_\theta)
  +(\sin\theta)^{-2}\,\partial_\phi^2$ in the patch. Identify orbital
  $L^2=-\hbar^2\Delta_{S^2}$ and angular eigenvalues
  $\hbar^2\ell(\ell+1)$ for spherical harmonics. This uses scalar
  angular modes, not a spin representation or an a priori fixed-`j` space.
  Use representative angular functions to test the operator and distinguish
  global spherical-harmonic conditions from the local chart calculation.
- [x] Verify the radial Hamiltonian on $R(r)$ with measure $r^2\,dr$
  and the equivalent one on $u(r)=rR(r)$ with measure $dr$. The latter
  is
  $-\hbar^2\partial_r^2/(2\mu)+\hbar^2\ell(\ell+1)/(2\mu r^2)-\kappa/r$.
  Verify radial norm and action identities on compactly supported smooth
  functions in $(0,\infty)$. State a separate boundary contract for
  physical radial solutions, including regularity at the origin, decay
  for bound states, and which realization is assumed. The local formula
  and punctured space do not establish a self-adjoint Hamiltonian or its
  spectrum. This first example need not solve the bound-state problem.
- [x] Add vertical-map, chart, section and operator tests to the explicit
  suite includes. Run the full current regression suite and the new
  executable example. Check existing finite geometry, weighted sections,
  affine maps, typed composition and configuration-line semantics remain
  unchanged. Document exactly what is executable and what remains
  conditional.

Verification: 2,168 passing assertions across 80 testsets. The standalone
hydrogen example and the legacy continuous-space example pass. The existing
notebook was not changed for this slice.

## Ownership and deferrals

Keep generic smooth overlap, Jacobian, metric and density logic together
under `src/geometry/` (for example `geometry/smooth/`). Keep local symbolic
section action and the typed transport bridge under
`src/representations/sections/`. Put hydrogen parameters, chart selection and
separation in `examples/` and tests, not in generic geometry. These are
indicative implementation locations, not a public type hierarchy.

Defer full atlas covers and gluing, global analytic domains, nontrivial
bundle transitions, gauge connections, spinor transport, curved-space
ordering or quantization ambiguities, and time-dependent representation
changes. Classical Lagrangian mechanics and a possible later QFT bridge
have a separate [roadmap note](future_roadmap.md#deferred-classical-fields-and-quantization).
