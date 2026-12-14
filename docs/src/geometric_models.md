# Geometric models and quantum-space adapters

`QExpr` remains the expression AST. Geometry supplies explicit construction data:
a base, a vector fiber specification, a bundle, a section model, and an optional
Hilbert structure. Geometry alone does not supply commutation relations or quantization.
Abstract Hilbert declarations and abstract algebra objects need no geometric origin.

```julia
sites = DiscreteBase(1:3)
B = Bundle(:wavefunction, sites;
    fiber_model=FiberModel(1; pairing=:standard),
    role=:wavefunction, triviality=:trivial)
μ = measure_on(sites, CountingMeasure(1:3); weights=(1,2,3))
H = hilbert_sections(B; measure=μ)
ψ = section(H, (1,2,3))
section_innerproduct(ψ, ψ) # 36
K = kernel_operator(H, [1 2 0; 0 1 1; 3 0 1])
apply_map(K, ψ)
```

Bases and bundles have explicit identity: equal names or equal site lists do not
identify separately constructed bases. Measures bind to that identity. Repeated
section constructions from the same bundle and analytic data produce the same
model object. Representations have separate occurrence identity: reuse a
`SpaceRepresentation` to create adapters for the same quantum support.

`BaseMap(source,target,images)` supports finite maps, typed composition and identities.
`BundleMap(source,target,base_map,matrices)` adds one linear fiber map per source
point, with explicit trivializations. It is a geometric map, not a quantum
operator; no automatic dagger or pushforward is supplied. Identity maps also work
on declared continuous bases and bundles. Continuous map evaluation beyond identity,
transition functions, sheaves and manifold calculations are not implemented
by these map types. The separate [local chart API](coordinate_transformations.md)
supports checked coordinate transitions on one physical base, formal scalar
section representatives, and selected differential actions.

`section_model` describes formal sections with explicit regularity.
`hilbert_sections` requires a base-compatible positive measure and a fiber pairing.
Finite standard-paired trivial bundles have executable inner products and complete
finite section spaces. Other accepted Hilbert structures are declarations, reported
by `geometry_conditions`; they are not analytic proofs. Arbitrary L² classes have
no point evaluation. `point_value` evaluates concrete finite `SectionData` only.

For L finite sites, a rank-one section model has dimension L; rank-two sections
have dimension 2L. The tensor product of L local two-dimensional state spaces has
dimension 2^L. `state_dimension` distinguishes these constructions. A bundle role
(`:wavefunction`, `:local_state`, `:classical_field`, or `:state_family`) records
intent and does not silently reinterpret one construction as another.

Finite multiplication and kernel operators are typed `QExpr` morphisms. Matrices
use site-major fiber coordinates. Kernel integration multiplies source columns
by counting weights. With source and target Gram matrices Ws and Wt, the adjoint
matrix is `inv(Ws) * A' * Wt`. `section_operator_matrix` and `apply_map` evaluate
supported sums, products, powers and adjoints; unsupported or unrepresented maps
fail explicitly. Numeric input is copied into immutable storage. No map registry
or global algebra rewrite rules are installed.

```julia
model = point_hilbert_model(:spin; dimension=2)
spin = HilbertSpace(model; algebra=pauli_algebra())
oscillator = ContinuousSpace(configuration_line_model(:oscillator))
space_model(spin)
space_representation(oscillator)
geometric_origin(oscillator)
geometry_conditions(oscillator)
```

`HilbertSpace(:H; ...)` stays an abstract Hilbert declaration. `ContinuousSpace(:H)`
uses the standard dimensionless configuration-line convention: complex line fibers,
real coordinate base, Lebesgue measure, declared L² completion and Schwartz operator
domain. These declarations accompany formal canonical calculations; they do not
prove essential self-adjointness, convergence or domains of arbitrary unbounded
operators. Existing states, generators, normal forms and perturbative operations
remain available through the representation-backed space adapters.
`geometry_conditions(expr)` also reports inherited declarations.

`OperatorRepresentation(presentation, space, images)` checks defining relations and
self-adjoint generator declarations using existing symbolic normal forms, then
`represent(expr, representation)` maps abstract terms to quantum expressions.
See [the typed maps and geometry notebook](../../examples/typed_maps_and_geometry.ipynb).
An algebra attachment is explicit; there is no universal quantization functor.

This implements the initial geometry and single-space bridge. The [finite composite checkpoint](composite_models.md) now adds occurrences,
sums/tensors, duality, embeddings, sectors and partial trace. The [finite Fock checkpoint](fock_models.md) supplies CAR, guarded exchange and
a phase-braid example. The local chart layer does not establish analytic
operator domains or general geometric quantization.
