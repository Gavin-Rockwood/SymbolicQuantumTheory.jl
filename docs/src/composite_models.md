# Finite composite models

This checkpoint supplies executable **finite complex Hilbert** composite maps in
the shared `QExpr` AST. The [finite Fock checkpoint](fock_models.md) now supplies occupation statistics.
This composite layer does not implement general
braiding, infinite-dimensional duality, or automatic analytic trace contracts.
The [progress checklist](../development/migration_progress.md) records what remains.

## Models, occurrences and order

```julia
ctx = MapContext(:finite; linear=true, dagger=true, monoidal=true, symmetric=true)
spin = finite_hilbert_model(:spin, 2; context=ctx)
left = occurrence(spin; name=:left)
right = occurrence(spin; name=:right)
pair = tensor_model(left, right)
```

`finite_hilbert_model` declares a concrete standard orthonormal coordinate
realization. A dimension on `abstract_hilbert_model` alone does not supply that
realization or duality. Each `occurrence` is distinct but records its parent model.
`occurrence(h)` also makes a fresh occurrence of an existing `HilbertSpace` or
`ContinuousSpace`, preserving its algebra and analytic assumptions.

`tensor_model` uses ordered, strictly associated factors: `(A⊗B)⊗C` and `A⊗(B⊗C)`
are the same construction; `A⊗B` and `B⊗A` are generally different. Tensor units
are explicit through `tensor_unit_model(ctx)`. Models must share a context.
`direct_sum_model(A,B)` has separate summand positions and dimension dim(A)+dim(B),
whereas the tensor has dimension dim(A)dim(B). Finite sums are currently nonempty;
zero-dimensional objects and infinite sums are deferred.

## Maps and their finite realizations

```julia
X = finite_map(:X, left, left, [0 1; 1 0])
Z = finite_map(:Z, right, right, [1 0; 0 -1])
XL = embed(X, pair, 1)
ZR = embed(Z, pair, 2)
expand(XL*ZR - ZR*XL) # zero by tensor interchange
finite_matrix(XL*ZR, pair)
```

`finite_map(name,source,target,matrix)` supports rectangular matrices, validates
endpoints, and freezes the numeric input. `finite_matrix(expr,source,target=source)`
evaluates supported typed sums, compositions, powers, daggers and tensor products.
Canonical inclusions, swaps and duality maps reconstruct with stable structural
identity; user `finite_map` declarations remain fresh.
Tensor coordinates follow `kron`: the leftmost factor changes slowest. Generic
morphisms without matrix data fail explicitly. Numeric evaluation does not install
matrix-specific relations on the source expressions. Arbitrary maps on the same
factor retain their ordered products.

`inclusion(sum,i)` and `projection(sum,i)` are typed biproduct maps.
`embed(local,product,i)` requires the selected occurrence and ordinary symmetry;
no factor is identified by a printed name.

`associator(A,B,C)`, `left_unitor(A)` and `right_unitor(A)` are identities under
the strict tensor convention, with correct endpoints. `swapmap(A,B)` requires
`symmetric=true` and finite realizations. A monoidal context alone cannot swap;
the implementation does not reinterpret an unsupported braid as an involution.

`dual_model(A)`, `evaluation(A)` and `coevaluation(A)` use a supported finite
orthonormal realization and satisfy both snake identities. The evaluation is
`A*⊗A → 𝟙`, and coevaluation is `𝟙 → A⊗A*`. This dual is basis-explicit; it is not
an inferred Riesz identification for arbitrary declared Hilbert or L² spaces.
Weighted sections retain their own weighted adjoint path; this finite coherent-map
API rejects them until an explicit orthonormal conversion is supplied. Real-fiber
section models are also outside this complex coherent-map implementation.

## Sectors and partial trace

```julia
V = [1 0; 0 0; 0 0; 0 1]
even = sector_model(pair, V*V'; basis=V, name=:even)
sector_inclusion(even)
sector_projector(even)
```

A projector-backed sector requires an explicit nonempty orthonormal basis V and
exact checks `V'V=I`, `VV'=P`. No eigenbasis or floating tolerance is silently
chosen. `sector_model(parent,:label)` instead records a formal sector with unknown
dimension and no executable inclusion/projector. The existing `SectorSpace` label
adapter uses this formal construction.

`tr(expr; model=finite_model)` requires a supported realization. For a tensor
model, `partialtrace(expr, positions; model=product)` contracts distinct factor
positions and returns a typed finite map on the remaining ordered factors.
Tracing all factors returns a scalar; tracing none returns the original expression.
It rejects missing factorization, incompatible endpoints, duplicate positions and
unsupported analytic realizations. No trace becomes available on arbitrary abstract
morphisms merely because their context has a dagger.

## Compatibility and geometric distinctions

The existing `TensorSpace`/`Signature` convention remains the ordinary ungraded
symmetric tensor adapter, exposed by `ordinary_tensor_context()` and `mapcontext`.
Its canonical support order and existing notebook notation remain unchanged.
`support_model(h)` records that adapter explicitly; it is a distinct construction
from `space_model(h)`, with no implicit morphism between unrelated contexts.
`space_model(TensorSpace(...))` uses those support occurrences. Legacy abstract
Hilbert assumptions remain declarations and do not gain finite bases from dimensions.
Legacy Fock declarations now expose formal construction records; explicit finite
Fock realizations and guarded exchange are documented in [Fock models](fock_models.md).

Three tensor constructions are deliberately separate:

- `fiberwise_tensor(B,C)`: exact common base, tensor fibers at each point.
- `external_tensor(B,C)`: product of two finite bases, tensor fibers at each pair.
- `tensor_model(H,K)`: tensor of state spaces, independent of bundle origins.

The implemented bundle products require known ranks, a common context and scalar
field, and explicit trivializations. They do not infer quantum algebras or identify
fiberwise sections with a many-body tensor state. Continuous external bundle
products and nontrivial transition functions are deferred.

See [the composites and Fock notebook](../../examples/composites_and_fock.ipynb) and
[the full migration plan](../development/bundle_backend_migration.md).
