# Implementation plan for SymbolicQuantumTheory.jl

**Coding assignments.** Assign all
coding tasks to Sol agents across every phase and the geometry branch.
This includes test code, fixes and refactors. The coordinating agent
plans the work and reviews the results.

The seven phases lead to one basis-independent calculation.
For a normalized ket
$\psi$, a unitary $U$ and an orthogonal projection $P$, derive

$$
p=(\psi^\dagger\circ U^\dagger\circ P\circ U\circ\psi)(1)
  =\|PU\psi(1)\|^2.
$$

The core establishes the equality. Canonical quantum mechanics supplies
the interpretation as a yes-outcome probability. The [design notes](00_overview.md)
define the mathematical behavior. The file layout and test organization
below are proposals. The checkboxes describe work to verify during implementation.

## Rebuild status

Phases 1–7, [map algebras](#map-algebras) and the
[quantum wrapper](#quantum-algebras) are complete.
All 1,362 assertions passed using `Pkg.test()` on Julia 1.13.2 and
the direct test runner on Julia 1.12.1, both with `-O0`.
All 21 [example notebooks](../examples/README.md) pass format validation.
The spin-½ and angular momentum notebooks ran in fresh Julia 1.13 kernels.

- The package retains its UUID. Mathematical objects use structural identity.
- The test runner includes `test/core/maps/composition.jl` and
  `test/core/maps/evaluation.jl` alongside the original space tests.
- Use `V1/` as reference material. Leave its source, tests and examples
  outside the new package's include tree.

## Build order

~~~mermaid
flowchart TD
    P1["1 · Spaces and structures"] --> P2["2 · Maps and evaluation"]
    P2 --> P3["3 · Relations and guarded rewrites"]
    P3 --> P4["4 · Products and pullbacks"]
    P4 --> P5["5 · Algebra and linear maps"]
    P5 --> P6["6 · Hilbert spaces and adjoints"]
    P6 --> P7["7 · Canonical measurement"]
    P4 --> G["Fiber bundles and sections"]
    G --> V["Vector bundles"]
    P5 --> V
~~~

Keep dependencies one-way. Core files never import quantum roles.
Later phases add methods for earlier queries and constructors. For
example, phase 2 defines the signature representation, phase 4 checks
product blocks, and phase 6 supplies the inner product's slot laws.
This lets the first map tests run without a field or a product space.

## Proposed source layout

Paths below are relative to `src/`. Each row gives the files to introduce
in that phase, in suggested include order. Use `SymbolicQuantumTheory.jl`
as the module entry point. The directories group related definitions.

| Phase | Directory | Julia files |
| --- | --- | --- |
| 1 | `core/` | `interface.jl`, `properties.jl`, `structures.jl`, `spaces.jl` |
| 2 | `core/` | `points.jl`, `membership.jl` |
| 2 | `core/maps/` | `function_spaces.jl`, `signatures.jl`, `maps.jl`, `evaluation.jl`, `composition_properties.jl`, `composition.jl` |
| 3 | `core/` | `relations.jl`, `domains.jl`, `rewriting.jl` |
| 3 | `core/symbolic/` | `scalars.jl`, `terminterface.jl`, `rules.jl` |
| 4 | `core/constructions/` | `products.jl`, `pullbacks.jl` |
| 5 | `core/algebra/` | `structures.jl`, `vector_spaces.jl`, `hom.jl`, `operations.jl` |
| 6 | `core/algebra/` | `inner_products.jl`, `hilbert_spaces.jl`, `bounded_maps.jl`, `duals.jl`, `adjoints.jl`, `operator_properties.jl` |
| 7 | `quantum/` | `formalisms.jl`, `qexpr.jl` |
| 7 | `quantum/canonical/` | `spaces.jl`, `adjoints.jl`, `products.jl`, `measurements.jl` |
| Map algebras | `core/algebra/` | `algebras.jl`, `actions.jl` |
| Quantum algebras | `quantum/` | `algebras.jl`, `simplification.jl`, `display.jl` |
| Geometry | `core/geometry/` | `fiber_bundles.jl`, `sections.jl`, `vector_bundles.jl` |

Declare shared query functions before adding methods that depend on
concrete types. For example, add membership methods specialized on
`Map` after defining `Map`. Keep the composition property list in
`composition_properties.jl` and introduce the corresponding checks as
their mathematical structures become available.

## How to verify a phase

Mirror the source directories under `test/`. Include each suite from
`test/runtests.jl` as it becomes runnable. Use `test/integration/` for
the calculations that cross layers. Run from the repository root using
the project's Julia 1.10 compatibility and existing dependency constraints.

~~~sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using SymbolicQuantumTheory'
julia --project=. -e 'using Pkg; Pkg.test()'
~~~

At each phase, verify package loading, the listed cases and all earlier
suites. Assert on expressions, spaces, properties and unresolved conditions.
Printed formulas alone cannot distinguish two symbols with the same name.

Add short Julia notebooks to [examples/](../examples/README.md) as each
phase introduces new features. Keep each notebook focused on one idea,
activate the repository project and show a concrete symbolic result.
Link it from the examples index and verify it in a fresh kernel.

## Phase 1 — Spaces, structures and properties

Build the [shared interface](core/interface.md), [structured spaces](core/structures.md)
and [space identity](core/spaces.md). Store immutable defining data.
Select a structure by query before dispatching on it. Reserve operation
map construction for the phases that introduce those operations.

**Acceptance tests** in `test/core/spaces.jl` and `test/core/structures.jl`

- [x] Two bare spaces named $X$ compare equal, hash equally and occupy
  one entry in a Julia `Set`. A space named $Y$ adds a second entry.
- [x] Reorder independent structures and repeat a declaration. Equality
  and hashing remain stable. Changing defining data or a property
  parameter produces a distinct space.
- [x] A child structure supplies its parent. Two distinct matching
  structures require an explicit selection in either tuple order.
- [x] Comparing or hashing a space terminates without constructing its
  operation maps. An absent declaration leaves the claim open.

## Phase 2 — Points, maps and composition

Add [function spaces](core/maps/function_spaces.md), [signatures](core/maps/maps.md)
and [composition](core/maps/composition.md). Distinguish the stored tree
from the ordered factors used for comparison and [property propagation](core/maps/composition_properties.md).
Start with ordinary maps and a shared property such as injectivity.

The Phase 2 API uses `Map(:f, X, Y)` or `Map(:f, Maps(X, Y))`.
Use `Point(X, :x)` for ordinary inputs and a `Map` for a member of
a function space. For `m = h ∘ (g ∘ f)`, inspect `m.arguments` for
the written pair `(h, g ∘ f)` and `factors(m)` for `(h, g, f)`.
For a product domain, an explicit signature can group input factors
into slots. Flattening the slots must recover the domain factors in order.

**Acceptance tests** in `test/core/maps/`

- [x] For $f:X\to Y$ and $g:Y\to Z$, $g\circ f$ has endpoints $X,Z$
  and operands `(g, f)`. Reject mismatched endpoints even for identities.
- [x] Both groupings of $h\circ g\circ f$ retain their written operands
  and expose the same ordered factors and guarantees. Check that inserting
  explicit identities preserves the other map's space, signature and
  declarations. Identity evaluation returns the original argument.
- [x] For $F:X\to\mathrm{Maps}(Y,Z)$, $F(x)$ is a map and $F(x)(y)$
  belongs to $Z$. A map-valued argument triggers evaluation. Never
  reinterpret a failed evaluation as composition.
- [x] Same-name points with different declarations remain distinct.
  Same-name primitive maps must also agree on their distinguished space
  and full signature. Additional membership leaves `.space` unchanged.

## Phase 3 — Relations, domain checks and scalar integration

Implement immutable [relations](core/relations.md), recursive
[domain checks](core/domains.md) and a single directed rewrite at a time.
Use the [symbolic integration plan](core/symbolic_integration.md) to test
TermInterface with the project's pinned Symbolics and SymbolicUtils versions.
Check premises before simplifying scalars or rebuilding a matched term.

The [local equations example](../examples/local_relations.ipynb) shows
how `substitute(expr, from, to, R)` uses an equation in scope and returns
the result with extended relations. `rewrite_once(expr, rule, R)` accepts
a selected directed rule, checks its premises and leaves the scope intact.
The [SymbolicUtils example](../examples/symbolic_rules.ipynb) shows how to
guard a pattern with a mathematical premise.

Use `domain_conditions(expr, R)` to inspect unresolved conditions.
Contradicted requirements raise an error. The [guarded operations example](../examples/guarded_operations.ipynb)
uses `guarded_divide(a, a)` to retain the denominator until a nonzero
assumption justifies cancellation. A native quotient simplified before
entering the core no longer carries this information.

**Acceptance tests** in `test/core/relations.jl`, `test/core/domains.jl`
and `test/core/symbolic/`

- [x] With $g\circ f=I_X$ supplied locally, reduce $g\circ(f\circ a)$
  to $a$. Leave $f\circ g$ alone. Repeat without the equation and
  verify that the first reduction is unavailable.
- [x] Union of two collections is order-independent and removes
  duplicates. Opposite rules coexist. An explicitly selected direction
  produces the same single step under either union order.
- [x] Substituting an equal symbol returns the expression and extended
  relations. Transfer injectivity locally. Neither the original symbol
  nor the original relations acquire the fact.
- [x] Reject a zero denominator. For unknown $a$, retain $a/a$ with
  $a\ne0$ visible. Reduce to $1$ only with sufficient evidence. Exercise
  the core division operation before native simplification can erase $a$.
- [x] Traverse and rebuild a composite through the symbolic bridge.
  Preserve operand order and reject a repeated-variable match between
  same-name maps with distinct declarations.

## Phase 4 — Products and pullbacks

Add [Cartesian products](core/constructions/products.md) and
[pullbacks](core/constructions/pullbacks.md). Reuse phase 3 to guard the
compatibility equation for a pullback pairing.

The [Cartesian product example](../examples/cartesian_products.ipynb)
shows how grouped inputs and block projections work. The
[pullback example](../examples/pullbacks.ipynb) uses `domain_conditions`
to inspect pending compatibility. Call `simplify_projection` with the
local relations to reduce a projection once its conditions hold.
Constructing a composition preserves the written map tree.

**Acceptance tests** in `test/core/constructions/`

- [x] Both groupings of $X\times Y\times Z$ give the same ordered
  factors. The projections on $X\times X$ select distinct positions.
- [x] All four calls `h(x,y,z)`, `h((x,y),z)`, `h(x,(y,z))` and
  `h((x,y,z))` have the same operands. The default signature has one
  unmarked slot. An explicit $(X\times Y,Z)$ signature keeps two slots.
- [x] For $f:X\times Y\to A$ and $g:Z\to B$, the product map applied
  to $(x,(y,z))$ yields $(f(x,y),g(z))$. Check the block projections.
- [x] Pullbacks defined by $x=y$ and $x^2=y$ differ on $(2,4)$.
  For symbolic $a,b$, retain the requirement $f\circ a=g\circ b$ until
  established. Only then simplify both projections of the pairing.

## Phase 5 — Algebra and linear maps

Implement [algebraic structures](core/algebra/structures.md), [vector
spaces](core/algebra/vector_spaces.md) and [linear map spaces](core/algebra/hom.md).
Construct operation maps on demand. Use the shared structure queries for
both the function space and vector space aspects of a Hom space.

The [vector spaces notebook](../examples/vector_spaces.ipynb) shows
how to compose a linear map with addition and check which coefficients
can pass through a real-linear map. The [linear map spaces
notebook](../examples/linear_map_spaces.ipynb) evaluates an operator
family and uses `collect_coefficients` to combine terms with the same
ordered factors. A local equation in `Relations` can establish equality
between differently ordered products for one calculation.

**Acceptance tests** in `test/core/algebra/`

- [x] Repeated requests for addition on $V$ give structurally equal maps
  $V\times V\to V$. A linear $T:V\to W$ composes with this addition
  and distributes over it.
- [x] Compatible linear maps compose into the Hom space over the common
  field. A member also belongs to the ordinary map space and retains its
  Hom space when evaluated through the larger space's identity.
- [x] For real-linear complex conjugation $C$, permit real scalars to
  pass through. Do not extract $i$ unchanged from $C(iv)$.
- [x] Verify $(S+T)(v)=S(v)+T(v)$. Collect $aAB+bAB$ as $(a+b)AB$
  while leaving $aAB+bBA$ uncollected without a commutation relation.
- [x] For a map $A$ into an endomorphism space, $A(t)$ is linear and
  $A(t)(v)$ is a vector. The outer map need not be linear in $t$.

## Phase 6 — Hilbert spaces, boundedness and adjoints

Build [inner products](core/algebra/inner_products.md), [completeness](core/algebra/hilbert_spaces.md),
[bounded maps](core/algebra/bounded_maps.md), [duals and adjoints](core/algebra/duals_and_adjoints.md)
and [operator properties](core/algebra/operator_properties.md) in that order.
This is where the earlier rules for signatures, composition and local
substitution meet.

The Phase 6 examples cover [inner product slots and completeness](../examples/inner_products.ipynb),
[bounds and Riesz expansion](../examples/bounded_maps_and_adjoints.ipynb),
[operator identities](../examples/operator_identities.ipynb) and
[restricted adjoint domains](../examples/restricted_adjoints.ipynb).

**Acceptance tests** in `test/core/algebra/` and `test/integration/operators.jl`

- [x] Check $b(iv,w)=-i b(v,w)$ and $b(v,iw)=i b(v,w)$, including a
  product vector space where each slot spans multiple factors.
  Finite dimension over $\mathbb R$ or $\mathbb C$ suffices for
  completeness. An unrelated complete metric alone does not.
- [x] For bounded $f:H\to\mathbb C$ and linear $g:\mathbb C\to H$,
  $h:H\to H$ on infinite-dimensional $H$, both groupings of $hgf$
  establish boundedness via $hg$. Leave boundedness of $h$ open.
  For two known bounds $M,N$, verify the composite bound $MN$.
- [x] Keep $A^\dagger$ symbolic with reversed endpoints. Explicit Riesz
  expansion gives the same action. Verify $(iA)^\dagger=-iA^\dagger$,
  $(BA)^\dagger=A^\dagger B^\dagger$ and the double adjoint for bounded
  maps with matching pairings. Changing a pairing changes the expression.
- [x] For a densely defined operator, retain the adjoint's own domain.
  Do not apply full-space product or double-adjoint rules on the strength
  of density alone. Keep unresolved vector membership visible.
- [x] Each of `Unitary()` and `OrthogonalProjection()` gives the same
  symbol and hash as its explicit components. Verify both cancellations
  for a unitary. For the unilateral shift $S$, reduce $S^\dagger S$
  and leave $SS^\dagger$ intact.
- [x] With unitary $A,B,D$ and local $AB=C$, rewrite $D(AB)$ to $DC$.
  The extended relations establish unitarity of $DC$ through $C$.
  Repeat with a local Hermiticity assumption on $D(AB)$ and check that
  it transfers to $DC$. Neither fact becomes a declaration on $C$.

## Phase 7 — Canonical quantum mechanics

Build [flat quantum expressions](quantum/formalisms.md) and the
[measurement walkthrough](quantum/hilbert_space_roadmap.md#first-calculation).
Interpret the complete chain using the operand roles. Keep the core
responsible for mathematical validity.

**Acceptance tests** in `test/quantum/canonical/` and
`test/integration/measurement.jl`

- [x] Atomic and composite expressions share `QExpr{CanonicalQuantumMechanics}`.
  Flatten nested sums and products separately, preserving order.
  Both groupings of $\psi\phi^\dagger\chi$ yield the same ket.
- [x] With $H=\mathbb C$, distinguish the scalar overlap from the
  outer-product operator even when all map endpoints coincide.
- [x] For kets, `Normalized()` expands to `Isometry()`. Check that
  $U\psi$ stays normalized and that $\psi\psi^\dagger$ for the first
  basis vector of $\mathbb C^2$ sends the second to zero.
- [x] An everywhere-defined linear operator can act on a ket without a
  boundedness declaration. Assign the bra role to a composed functional
  only with continuity evidence. A restricted operator still requires
  an admissible input.
- [x] Construct the five factors below and check every intermediate
  endpoint. Evaluate the complete map at $1$ to obtain the scalar.

$$
\mathbb C \xrightarrow{\psi} H \xrightarrow{U} H
\xrightarrow{P} H \xrightarrow{U^\dagger} H
\xrightarrow{\psi^\dagger} \mathbb C
$$

- [x] Derive the opening norm formula using $P^\dagger P=P$. Verify
  $p(I)=1$, $p(0)=0$, $p(I-P)=1-p$, $0\le p\le1$ and invariance
  under a global phase. Keep the projected ket's original norm.
- [x] Reject the same rewrite for $I/2$. Its expectation is $1/2$
  while the squared norm is $1/4$.

The [Phase 7 notebooks](../examples/README.md#phase-7) show the role
checks, the symbolic calculation and a two-dimensional example with
exact rational amplitudes.

## Map algebras

Use [local composition and point rules](core/algebra/map_algebras.md)
across ordinary spaces, including maps between a base and total space.
The [example notebook](../examples/algebra_actions.ipynb) also applies
the same interface to spin raising maps.

**Acceptance tests** in `test/core/algebra/composition_rules.jl`

- [x] Support compositions across several spaces and point actions in
  one local scope. Check a bundle map covering a base map.
- [x] Instantiate [parameterized rules](core/algebra/map_algebras.md#rules-with-parameters)
  on demand for map products and point actions. Check the resulting
  expressions against the same spaces and domain conditions.
- [x] Reduce $\pi\circ s$ to $\mathrm{id}_B$ and show $s\circ\pi$
  is idempotent using only the declared section law.
- [x] Keep unresolved membership visible and check conditional rules,
  incompatible endpoints, cycles and rewrite limits.
- [x] Apply two raising steps in separate spin spaces with exact coefficients.

## Quantum algebras

Wrap a core `Algebra` with [local quantum rules](quantum/algebras_and_families.md#quantum-rules-on-a-fixed-system).
Use the [spin-½ notebook](../examples/spin_half.ipynb) to compare the
operator calculation with the underlying action on vectors. The
[angular momentum notebook](../examples/angular_momentum.ipynb)
keeps $j$ and $m$ as the two arguments of one state family, with
$m$ ranging from $-j$ to $j$ in unit steps.

**Acceptance tests** in `test/quantum/canonical/algebras.jl`,
`test/quantum/canonical/display.jl` and `test/quantum/canonical/angular_momentum.jl`

- [x] Use `@algebra` with maps or with quantum expressions. Keep
  `QAlgebra{F}` rules and their core counterparts local to the calculation.
- [x] Check products, commutators, ket actions and scalar overlaps, including
  both groupings of $J_+J_-|\uparrow\rangle$.
- [x] Distinguish zero kets from scalar zeros. Preserve system and role
  checks when the Hilbert space is the scalar field.
- [x] Render named kets, bras, overlaps and outer products in Dirac notation.
- [x] Preserve both labels in `ket((j, m), H)` and render the ket, its
  adjoint and overlaps in Dirac notation.
- [x] Declare operators and a basis with dependent labels. Use
  `simplify(expr)` to apply the bound algebra. Verify that the
  corresponding rules act on vectors in the core.
- [x] Use one set of operators for multiple values of $j$. Check both
  ladder products independently at the endpoints and in the interior,
  then use their difference and sum to verify the commutator and $J^2$.

## Geometry branch

After phase 4, implement [fiber bundles](core/geometry/fiber_bundles.md)
and [sections](core/geometry/sections.md). Add [vector bundles](core/geometry/vector_bundles.md)
once phase 5 supplies linear structure. This branch can progress
independently of phases 6 and 7.

**Acceptance tests** in `test/core/geometry/`

- [ ] For a section $s$ of $\pi$, simplify $\pi\circ s\circ f=f$.
  Show $s\circ\pi$ is idempotent and leave it distinct from the identity
  in a trivial bundle with a nontrivial fiber.
- [ ] Check the Möbius seam condition $q(1)=-q(0)$. Accept the zero
  section and reject a nonzero constant choice.
- [ ] Form $s+t$ through $E\times_M E$ and retain its section space.
  Reject fiberwise addition over provably different base points.

## After the first calculation

Use the passing measurement suite as the baseline for later work on
tensor products, mixed states, dynamics, unbounded observables and Fock
spaces. Mixed-formalism operations and general proof search remain open.

[Overview](00_overview.md) · [Handoff](HANDOFF.md) · [Consistency review](consistency_review.md)
