# Tensor products and local actions

**Core milestone.** Use two independent realizations of
[the charge algebra](../../quantum/algebras_and_families.md#reusing-the-same-declaration)
to calculate $N_1N_2|2,3\rangle=6|2,3\rangle$. The same construction
works for vector spaces and local map algebras. Sections 1–3 describe
the [algebraic implementation](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb).
Sections 5–6 describe [symbolic quantum products](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_transmons.ipynb).
Section 7 covers [map generation](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/generate_map.ipynb).
Hilbert completion in section 4 remains separate future work.

## First calculation with the existing quantum interface

Use the public accessors to get ordinary maps, vectors and local rules.
Everything after that conversion belongs to core.
In the [notebook output](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb),
`(2,)(1)` is the ket with label 2 evaluated at the scalar 1.
It represents the vector $|2\rangle$.

~~~julia
q1, q2 = Charge(:q1), Charge(:q2)
N1, N2 = generate_map(q1.N), generate_map(q2.N)
x, y = ket_vector(q1.charge(2)), ket_vector(q2.charge(3))

T = q1.space ⊗ q2.space
rules = tensor_rules(T, q1.core, q2.core)
v = x ⊗ y
A = embed(N1, T, 1)
B = embed(N2, T, 2)

@assert simplify(A * B, rules) == simplify(N1 ⊗ N2, rules)
@assert evaluate(A * B, v, rules) == 6 * v
@assert evaluate(B * A, v, rules) == 6 * v
~~~

Here $A=N_1\otimes I_2$ and $B=I_1\otimes N_2$ belong to the same
[endomorphism algebra](../algebra/hom.md). Their multiplication already
means composition. The new operations construct that common space and
its maps. Leave ordinary map multiplication and the intermediate-space
check in [composition](../maps/composition.md) intact.

The [integration tests](../../../test/integration/tensor_actions.jl) check
this calculation, a shift and a sum of product vectors. They also cover
local rules using only core declarations. The calculation uses the
existing quantum accessors and requires no second basis declaration,
matrix realization, charge cutoff or global registry.

## 1. Tensor spaces and vectors

Distinguish two ways to address factors. In an ordinary tensor
construction positions distinguish the copies in $V\otimes V$. For
independent labelled systems the labels already distinguish the copies.
Use a finite indexed family of spaces for those systems, as described
in [symbolic endpoints](#5-symbolic-endpoints).
The first calculation above gives one positional realization.

Use `indexed_tensor` to supply the assignments directly. The same keys
identify each factor in the space, the vector and the local algebra
rules. The order of the arguments can differ in all three calls.

~~~julia
T = indexed_tensor(:left => q1.space, :right => q2.space)
v = indexed_tensor(:right => y, :left => x)
rules = tensor_rules(T, :right => q2.core, :left => q1.core)
A = embed(N1, T, :left)
B = embed(N2, T, :right)
@assert v.space == T
@assert evaluate(A + 10 * B, v, rules) == 32 * v
~~~

The labels name occurrences. They also distinguish two copies of a
single space. To switch from a positional calculation to a labelled
one, assign the keys consistently to every input and operator.

Use `tensor` with infix spelling `⊗` for the algebraic tensor product over
one scalar field. Infer the field when unique and allow an explicit
selection. Check every factor. Follow the existing `Space`, `Point` and
`Map` representation and structural equality, including rebuilding,
hashing and display.

- Flatten adjacent positional tensors of the same kind and field in
  written order. Both groupings of $U\otimes V\otimes W$ agree. Retain
  every position in $V\otimes V$. Never sort by names or hashes.
- Preserve a vector space's identity as one factor even if it has
  [Cartesian product](products.md) structure. Tensor positions do not
  become function argument slots. When dimensions are known, multiply
  them. Two factors of dimensions 2 and 3 give dimension 6.
- Model the canonical multilinear map from the Cartesian product to
  the tensor space. Its value on $(x,y)$ is the pure tensor $x\otimes y$.
  A multilinear map on the factors determines a unique linear map on
  the tensor product by its values on pure tensors. This is the defining
  property. The first implementation needs only the induced maps below.
- Pull scalars from any slot into one coefficient, preserve a typed
  zero and extend over finite sums by linearity. Keep expansion lazy
  until evaluation or explicit expansion needs it. Do not assume an
  arbitrary point of the tensor space factors. There is no projection
  recovering $x$ from $x\otimes y$.

## 2. Tensor maps and embedding

For $f_i:V_i\to W_i$ linear over the selected field, construct a member
of $\operatorname{Hom}(\bigotimes_i V_i,\bigotimes_i W_i)$ with action

$$
(\bigotimes_i f_i)(\bigotimes_i x_i)=\bigotimes_i f_i(x_i).
$$

Allow rectangular maps. Validate the ordered input blocks against
their source spaces. If a vector has no known decomposition, retain
the typed application. If a map acts on a whole block, keep that
block intact unless the map itself factors.

For a local endomap, `embed(f, T, i)` inserts identities in the other
positions. Check the selected position and endpoints. Infer the position
only for a unique match. Require an index for $V\otimes V$, including
when both factors use the same algebra. A permutation of positions
requires an explicit map.

Orient simplification towards one tensor of local compositions whenever
the intermediate blocks match.

$$
(f_1\otimes f_2)\circ(g_1\otimes g_2)
   =(f_1\circ g_1)\otimes(f_2\circ g_2).
$$

Remove local identities and recognize the tensor of identities as the
joint identity. This proves that disjoint actions commute. For example,
$(A\otimes I)(I\otimes B)(C\otimes I)=(AC)\otimes B$. Preserve the
order of $A,C$ even when other factors intervene. A general joint
map between the two actions prevents this reduction. Never swap
arbitrary maps to find a matching rule.

## 3. Local algebra rules

`tensor_rules(T, a, b)` pairs each position with an existing
[core algebra](../algebra/map_algebras.md). Pass `T` explicitly because
an `Algebra` may have `space === nothing`, including the rules compiled
by [quantum declarations](../../../src/quantum/formalisms/canonical/algebras/rules.jl). Validate
any specified local space. Keep the ordered rule sets separate from
the structural identity of `T`.

1. Apply interchange to compatible tensor maps. Send each resulting
   local composition to the existing product simplifier for its slot.
2. On pure inputs, call the existing local evaluation path with the
   corresponding vector and algebra. Reuse parameterized actions,
   premises and local relations. Combine the returned coefficients
   once. On sums, apply the same operation linearly.
3. Preserve domain conditions and established properties through
   [checked rewrites](../relations.md). Share the step budget across
   local calls and retain cycle detection. Keep a missing rule symbolic.
   Never pool the rules by generator name or mutate either realization.

Check that $S_1S_2^\dagger|2,3\rangle=|3,2\rangle$, while
$N_1S_1|2,3\rangle=3|3,3\rangle$ and
$S_1N_1|2,3\rangle=2|3,3\rangle$. Test a local zero, a symbolic label,
two distinct scalar overrides, and a premise valid in only one slot.

## 4. Inner products and completion

This section concerns explicit core spaces and maps.
[Symbolic overlaps and measurements](../../quantum/hilbert_space_roadmap.md#joint-quantum-measurements)
use `QExpr` multiplication and local simplification independently of
this construction.

The induced pairing on pure tensors is

$$
\langle x_1\otimes x_2,y_1\otimes y_2\rangle
  =\langle x_1,y_1\rangle\langle x_2,y_2\rangle.
$$

Extend conjugate-linearly in the first slot and linearly in the second.
For finite-dimensional Hilbert factors use the existing completeness
criterion. In general `hilbert_tensor` denotes the completion for this
pairing. Record the canonical inclusion of the algebraic product and
reuse it for pure vectors and finite sums. Avoid silently identifying
the two spaces in infinite dimension.

- Bounded local maps extend to the completed product. Multiply known
  norm bounds. For compatible bounded adjoints use
  $(A\otimes B)^\dagger=A^\dagger\otimes B^\dagger$. In particular
  two unitary factors yield a unitary tensor.
- For scalar-source maps, identify $K\otimes K$ with $K$ via scalar
  multiplication and its inverse $z\mapsto z(1\otimes1)$ when forming a
  joint state map. Apply the dual identification to scalar targets.
  Preserve a genuine one-dimensional system occupying a factor.
- The charge example computes on finite sums of basis vectors, as in
  the [charge domain notes](../../quantum/algebras_and_families.md#the-domain-of-the-charge-operator).
  The current declaration is formal. It gives no bounded extension of
  $N$ to the completion. Retain any explicit domain restrictions and
  decline unsupported lifts. A general theory of unbounded products
  is separate work.

## 5. Symbolic endpoints

**Design decision.** A joint `QExpr` tracks its exposed inputs and
outputs. Constructing or simplifying it keeps the original local maps.
The explicit core tensor construction in sections 1–3 is available for
realization and comparison. Hilbert completion is independent of this
symbolic operation.

Use two unordered sets of system identities. The empty set denotes
the scalar unit. A physical system with carrier $\mathbb C$ still has
its own identity. Use the same structural identity for repeated
realizations of the same system. Different names for operators alone
do not establish independent systems.

| Expression | Inputs | Outputs |
| --- | --- | --- |
| `q1.N` | $\{H_1\}$ | $\{H_1\}$ |
| `q2.charge(3)` | $\varnothing$ | $\{H_2\}$ |
| `q1.N * q2.N` | $\{H_1,H_2\}$ | $\{H_1,H_2\}$ |
| `q1.N * (q2.charge(3) * q1.charge(2))` | $\varnothing$ | $\{H_1,H_2\}$ |
| `q1.charge(2)' * q1.charge(2)` | $\varnothing$ | $\varnothing$ |

Use `*` for all quantum products, including products of independent
kets. There is no separate `⊗` operation on `QExpr`. The core retains
`⊗` for explicit tensor products of spaces, vectors and maps.

Keep the flat written product. Read each system's local factors in
their original order, composing from right to left with the existing
role checks. Take the union of the resulting local inputs and the union
of the local outputs separately. When multiplying an operator by a ket
or bra, require the operator's systems to be a subset of the ket's
outputs or the bra's inputs. An adjoint exchanges inputs and outputs.
Keep local bindings even when an overlap closes both endpoints.

Disjoint factors may pass each other. Keep the ordering and rules
within each algebra. Two kets on the same system still fail the local
composition check. An interacting bosonic lattice can expose one
many-body space with one algebra. Site indices and internal commutation
relations stay inside that algebra.

### Addition

**Decision.** A sum of local endomaps acts on the union of their
systems. Each term leaves the other systems unchanged. Reversing the
terms preserves the endpoints. Repeating a term contributes twice.
The union applies only to the system identities.

Kets can be added when their output systems agree. The order in which
those systems were supplied is immaterial.

| Sum | Result |
| --- | --- |
| `q1.N + q2.N` | An operator with both input and output set $\{H_1,H_2\}$ |
| `q1.charge(2) + q1.charge(3)` | A superposition on $H_1$ |
| `q1.charge(2) + q2.charge(3)` | Invalid because the output systems differ |
| `q1.charge(2) * q2.charge(3) + q2.charge(2) * q1.charge(3)` | A superposition on $\{H_1,H_2\}$ |

## 6. Quantum interface check

The [two-transmon example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/two_transmons.ipynb)
uses the charge declaration from section 1. These checks use the
same local rules as the explicit tensor calculation.

~~~julia
ψ = q1.charge(2) * q2.charge(3)
@assert simplify(q1.N * q2.N * ψ) == 6 * ψ
@assert simplify((q2.N * q1.N) * ψ) == 6 * ψ
@assert simplify(q2.N * (q1.N * ψ)) == 6 * ψ
@assert simplify((q1.N + q2.N) * ψ) == 5 * ψ
@assert simplify((10 * q2.N + q1.N) * ψ) == 32 * ψ
@assert simplify(q1.S * q2.S' * ψ) == q1.charge(3) * q2.charge(2)
~~~

The local action leaves the second charge unchanged. A single
multiplication call can supply both factors of the joint ket.

~~~julia
@assert simplify(q1.N * ψ) == 2 * ψ
@assert simplify(q1.N * q2.charge(3) * q1.charge(2)) == 2 * ψ
@assert simplify(q1.N * (q2.charge(3) * q1.charge(2))) == 2 * ψ
~~~

The product `q1.N * q2.charge(3)` raises `DimensionMismatch` immediately.
Inspect `ψ.codomain` and `q1.N.domain` to see the available and required
systems. Each query returns a fresh set. The [joint tests](../../../test/quantum/canonical/joint_expressions.jl)
check subsequent actions and compare with explicit core evaluation.
Conflicting rules on the same system still fail at [scope merge](../../../src/quantum/formalisms/canonical/algebras/bindings.jl).

## 7. Generating one map

`generate_map(expr)` constructs the core map described by the entire
expression. The symbolic product keeps its local factors until this
conversion. The result uses the algebraic tensor product. Ordinary core
composition still requires matching intermediate spaces.

Each end of a map is determined separately by the systems exposed there.

| Exposed systems | Core space |
| --- | --- |
| None | The scalar field $K=\mathbb C$ |
| One | Its original space $H$ |
| Two or more | The indexed tensor product with each system space as its key |

In particular, $T$ for two transmons is
`indexed_tensor(q1.space => q1.space, q2.space => q2.space)`.
Matching both maps and vectors by these keys makes the representation
independent of the order of the factors. The explicit labels from
section 1 describe a separate choice of keys. In the following table
`k1` and `k2` are kets on their respective systems, and `ψ = k1 * k2`.

| Expression | Generated map | Action |
| --- | --- | --- |
| `q1.N * q2.N` | $T\to T$ | $x\otimes y\mapsto N_1x\otimes N_2y$ |
| `q1.N + q2.N` | $T\to T$ | $x\otimes y\mapsto N_1x\otimes y+x\otimes N_2y$ |
| `k1 * k2` | $K\to T$ | $z\mapsto z(k_1(1)\otimes k_2(1))$ |
| `q1.N * ψ` | $K\to T$ | $z\mapsto z(N_1 k_1(1)\otimes k_2(1))$ |
| `ψ' * ψ` | $K\to K$ | $z\mapsto z\langle\psi,\psi\rangle$ |

The scalar unit identification sends $z$ to $z(1\otimes 1)$ on
input and $a\otimes b$ to $ab$ on output. With several scalar slots,
apply the input coefficient once. Only slots identified as scalar units
by their roles disappear. An actual system with carrier $K$ keeps its
key. An explicit ket on that system still contributes a physical factor.
The core constructor `tensor_unit_map(entries, input_keys, output_keys, field)`
takes a tuple of key–map pairs. The two lists of keys specify which
factors to retain at each end. A factor may be omitted only where its
endpoint is the field.

For operator sums each term needs the same endpoints. Supply identity
maps on its untouched systems. For products keep the order of the maps
on each system. Applying a generated operator with local rules and
simplifying the symbolic action give two ways to check a calculation.
Generation alone does not apply the basis rules of a declaration.

[Implementation checklist](../../implementation.md#joint-map-generation) · [Overview](../../00_overview.md)
