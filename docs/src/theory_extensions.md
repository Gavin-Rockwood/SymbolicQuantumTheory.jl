# Theory records and extension examples

`QuantumTheory(name; role, geometry, history_base, state_model, algebra,
representation, conditions, data)` joins optional declarations. It never derives
an algebra, state space, or quantization from geometry. A matrix representation
supplies its presentation and must match a supplied finite model's dimension.
Mechanics distinguishes the history base from the configuration base. An
algebra-first theory can omit both geometry and a state-space model.

See the executable [theory examples](../../examples/theory_extensions.ipynb) and
[future roadmap](../development/future_roadmap.md) for scope and deferred work.

## Finite states and lattice systems

`AlgebraicState(representation, rho; atol=0)` checks a finite density matrix
(normalized, Hermitian, positive within the explicit numerical tolerance).
`state_value(state, expression)` evaluates the positive functional
`tr(rho * represent(expression, representation))`. A nonfaithful representation
does not impose its kernel as relations on the abstract algebra.

`lattice_theory(name, DiscreteBase(sites), local_model)` creates distinct local
occurrences and their ordinary symmetric tensor product. `site_model` retrieves
an occurrence; `lattice_operator(theory, site, matrix)` embeds a finite local map.
Fermionic factors require the separate Fock APIs, not this ordinary tensor helper.

## Explicit transport and field declarations

`FiberTransport(source, target, forward, inverse; unitary=false)` checks endpoints
and both inverse equations using finite realizations. `transport(x, frame)` maps
source operators or kets forward; `pullback(x, frame)` maps target objects back.
`transport_connection(frame, t)` computes `inverse * differentiate(forward, t)`.
The models and bases are fixed: parameter dependence lives in scalar coefficients
of the chosen maps. This is a checked change of frame, not automatic parallel
transport on a nontrivial bundle. The example verifies the induced commutator
term in the derivative of a pulled-back constant observable. Pass `space=model`
to `commutator` when using that finite realization: constructing a large free
polynomial first can be much more expensive than reducing the finite maps.

`SmearedField(name, labels, pairing)` declares a finite real test-function span
with a concrete positive-definite symmetric pairing and canonical field/momentum
relations. `smear(field, coefficients; kind=:field)` or `kind=:momentum` forms
linear combinations. Select `field_strategy(field)` explicitly to use the CCR.
No dynamics, vacuum, continuum representation, or domain theorem is inferred.

## Isotony is separate from locality

`ObservableRegion(name, sites, presentation)` records a finite region.
`RegionInclusion(source, target, homomorphism)` currently certifies injective
renamings between free presentations, in addition to checking site inclusion
and preserving self-adjointness declarations in star presentations.
These arrows compose. Inclusion alone supplies no commutator relation.
`declare_locality(left, right)` requires disjoint source regions and a common
ambient region; it returns a new presentation and cross-generator commutator
relations. Its selected rewrite strategy leaves the original ambient algebra
unchanged. Quotient-algebra embeddings need a future injectivity certificate.

## A narrow algebraic-geometric adapter

`PolynomialRing(name, generators)` represents commutative polynomials over the
rationals using Symbolics scalars. `ring_generators`, `polynomial`, and `RingMap`
support checked arithmetic and substitution. Distinct ring declarations remain
distinct even when their displayed names match. Only rational coefficients and
nonnegative integer powers are accepted; fractions, transcendental functions,
quotients, and localizations are outside this adapter.

`CoordinateMap(source_chart, target_chart, pullback_ring_map)` reverses the ring
arrow. The example verifies contravariant composition explicitly.
`FreeModule(ring, rank)`, `ModuleElement`, and `ModuleMap` implement finite free
modules and semilinear matrices. `base_change(phi, module)` returns the target
free module and canonical semilinear map. `restrict_scalars(phi, module)` keeps
the underlying carrier with scalar action through `phi`; it makes no claim that
the restricted module is finite free. Use `scalar_action` for that action.

These records share `domain`, `codomain`, `compose`, `identitymap`, and `apply_map`
protocols. They are scalar/module adapters, not another quantum expression AST.
No Hilbert pairing or adjoint is implicit: adjoints of these extension objects
raise an error. `AffineChart` is a coordinate-ring wrapper, not an implemented
scheme or sheaf.
