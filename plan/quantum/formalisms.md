# Physical formalisms and quantum expressions

The two routes below share the same core. One describes fields
and their dynamics. The other describes states and operators.

~~~mermaid
flowchart TD
    B[Configuration bundle] --> S[Sections as fields]
    B --> J[Jet bundles]
    J --> L[Lagrangian densities]
    S --> A[Action functionals]
    L --> A
    I[Integration] --> A
    A --> V[Variational equations]
    H[Complex Hilbert spaces] --> O[Linear operators and adjoints]
    H --> T[Completed tensor products]
    T --> F[Symmetric or antisymmetric Fock space]
    O --> Q[Canonical quantum mechanics]
    F --> N[Many-body quantum mechanics]
    Q --> N
~~~

## A first example in 0+1 dimensions

Take time as the base $M=\mathbb{R}$ and let $Q$ be the configuration space.
For the trivial bundle

$$
\pi:\mathbb{R}\times Q\to\mathbb{R},\qquad \pi(t,q)=t,
$$

a trajectory $q:\mathbb{R}\to Q$ determines the section $s(t)=(t,q(t))$.
The section law says exactly that the time coordinate of $s(t)$ is $t$.
For a smooth trajectory on a smooth $Q$, the first jet of $s$ records
$(t,q(t),\dot{q}(t))$.
This gives a first-order Lagrangian the data it needs to define an action

$$
S(s)=\int_{t_0}^{t_1}L(t,q(t),\dot{q}(t))\,dt.
$$

For a canonical description, choose a complex Hilbert space $\mathcal{H}$.
Writing $\mathbf{1}=\mathbb{C}$ for the tensor unit, the same composition law
now distinguishes several physical operations.

| Expression | Map | Interpretation |
| --- | --- | --- |
| $\psi$ | $\mathbf{1}\to\mathcal{H}$ | Ket |
| $\phi^{\dagger}$ | $\mathcal{H}\to\mathbf{1}$ | Bra |
| $A\circ\psi$ | $\mathbf{1}\to\mathcal{H}$ | Operator acting on a ket |
| $\phi^{\dagger}\circ\psi$ | $\mathbf{1}\to\mathbf{1}$ | Inner product, identified with a complex scalar |
| $\psi\circ\phi^{\dagger}$ | $\mathcal{H}\to\mathcal{H}$ | Outer product |

All maps in the table are complex-linear. Bras are continuous. The scalar associated
with $\phi^\dagger\circ\psi$ is its value at $1\in\mathbb C$.
Here $A$ is defined on all of $\mathcal{H}$. Unbounded operators
will require explicit domains. The tensor unit above also plays a different
role from the one-point space used to describe points of an ordinary space.

### Why evaluation and composition have separate notation

Suppose the action $S$ is defined on a space $\mathcal{A}\subseteq\Gamma(E)$ of admissible
sections. A section $s$ has two roles. As a map $s:M\to E$, it can
be composed with the projection to form $\pi\circ s$. As a point of
$\mathcal{A}$, it can be passed to $S$ to form $S(s)$. The first expression
is a map on $M$. The second is a real value for a real-valued action.
Parentheses always denote evaluation, even when the argument is itself a map.

### Quantization

The time base can stay fixed when moving from a one-particle Hilbert space
to a Fock space. The choice of quantization, particle statistics, and
Hamiltonian requires additional physical input. The bundle alone determines
none of them.

## Quantum expressions

The mathematical engine can check whether two maps compose without knowing
what a ket is. A quantum formalism supplies that interpretation. For
example, canonical quantum mechanics interprets an operator acting on a ket
as composition and recognizes the resulting map as another ket.

`QExpr{F}` has one type parameter, the quantum formalism `F`. Each expression
stores its operation in `.method` and its tuple of operands in `.arguments`.
Atomic and composite expressions within a formalism share the same type.
An optional `.algebra` binding selects the local rules for `simplify(expr)`.
Products, sums and adjoints carry each participating system's binding
forward. Two conflicting bindings for the same system raise an error.
The bindings do not participate in mathematical equality or hashing.

Under the common abstract type `QuantumFormalism`, the
`CanonicalQuantumMechanics` branch includes kets, bras, and operators.
A future Lagrangian formalism could define fields and action functionals.
The [expression migration plan](expression_runtime.md) separates each
formalism's operations from the theory, background and representation.
Its [field theory checks](expression_runtime.md#field-theory-design-checks)
cover curved spacetimes, gauge theory, TQFT and CFT.

### Formalism boundary

**Design decision for the reorganization.** Keep `core/` independently
loadable. The shared quantum layer depends on core. Each formalism under
`quantum/formalisms/` extends the shared interface and can use core
directly. A formalism must be removable without editing the shared layer
or any other formalism. See the [layout review](../source_inventory.md#organization-review).

The [shared constructor](../../src/quantum/expressions/qexpr.jl)
keeps the single type parameter in `QExpr{F}`. It stores the operation,
operands, algebra context and private `_metadata`. At construction it calls
`expression_metadata(F, method, arguments)`. The default method returns
`nothing`. Only the formalism interprets the result. Rebuilding an
expression from changed operands recomputes it.

The [canonical implementation](../../src/quantum/formalisms/canonical/expressions.jl)
caches a tuple of participating systems. The scalar overlap `ψ' * ψ` has no open
endpoints but still involves the systems of `ψ`. A cached tuple of
systems and a description of the open endpoints serve different purposes.
Constructing the expression must stay cheap and avoid generating a map.

The shared layer dispatches equality and hashing through the same
comparison key, `quantum_argument_identity(expr)`. By default it preserves operand
order. Canonical mechanics can group independent factors while keeping
the order on each system. Neither local rule bindings nor derived
metadata contribute independently to equality or hashing.

The [canonical entry point](../../src/quantum/formalisms/canonical/canonical.jl)
supplies `QExpr(value)`. The [isolation tests](../../test/quantum/expressions/shared.jl)
load core, the interface and shared expressions without canonical mechanics.
Two test formalisms construct, flatten, compare, hash and print expressions
without Hilbert spaces or system labels.

[Shared display](../../src/display/display.jl) loads after core and before
the quantum interface. It renders scalar labels, map signatures, paths and
structure graphs [without a quantum formalism](../../test/core/maps/shared_display.jl).
The [canonical adapters](../../src/quantum/formalisms/canonical/display/diagram_adapters.jl)
use the map space to recognize ket and bra roles, including the space of
a map evaluated at a point. A constructed point can dispatch on its
constructor. Each formalism can supply its own notation through these methods.

### Quantum execution contract

Every function defined or overloaded under `src/quantum/` must use
the least information needed to establish its result. This applies to
construction, arithmetic, simplification, validation, measurement,
representations and display, including methods extending Julia or core
functions.

1. Check the consistency of declarations when building an algebra.
   The formal layer can validate signatures, derive consequences and
   record the hypotheses under which a rule applies. Store this evidence
   with the rule. For instance, a declared action of an adjoint on a
   basis vector gives no guarantee of a bounded full-space adjoint.
2. Evaluate ordinary `QExpr` operations using the expression, its endpoints,
   prepared rules and scoped facts. Reuse action and overlap code across
   operations. Preserve unresolved expressions and conditions when proof
   is unavailable. Respect declaration precedence and expansion budgets.
   Never assume an infinite sum converges or enumerate a basis just to
   obtain a scalar.
3. Keep explicit realization available through `generate_map`, `interpret`
   and requests for the formal structure of a map. An ordinary rewrite
   must not silently realize the expression to decide whether it applies.
4. Dispatch on the argument type. Core owns operations on `Map` and
   loads independently. The shared quantum layer owns the `QExpr{F}`
   interface. A formalism supplies specialized methods for its own `F`.
   An unsupported formalism must never silently acquire canonical
   mechanics or trigger `generate_map`.

For example, `tr(M)` and `ptrace(M, keys)` on a core map are formal
operations. Canonical `tr(A)` checks the declaration for the exact
operand and otherwise returns a symbolic sum. Its simplification and
`ptrace(A, systems)` share the contractions used by `expectation`.
See the [trace design](traces.md) for the rank-one identity and the
conditions for its use.

**[Migration status and sequence](expression_runtime.md#delivery-order).**
Canonical states and operators now carry immutable
[atoms](../../src/quantum/formalisms/canonical/atoms.jl).
Explicitly imported maps retain their formal data.
The [canonical runtime](../../src/quantum/formalisms/canonical/runtime.jl)
supplies scalar arithmetic, pairings, domain conditions and property
checks for ordinary expressions. A restricted action retains its input
membership condition, including when a scalar multiplier is zero.
Single-system measurements defer their map and proof equations until
inspection. See the [measurement guide](../../docs/guide/measurements.md).

The [coupler calculation](joint_action_simplification.md#matrix-elements-with-symbolic-coefficients)
illustrates the distinction. Once the ladder actions have been declared,
the transition needs their coefficients, updated labels and overlaps.
The [instrumented calculation](../../benchmark/expression_runtime.jl)
now counts zero map constructions, interpretations, compositions,
evaluations and calls to `generate_map`, including the four input states.

Keep checking these invariants as new formalisms are introduced.

| Area | Evidence needed by ordinary expressions | Check |
| --- | --- | --- |
| Basis states and operators | Family, instance, indices, endpoints, pairing and declared properties | Construct and print a labeled state without constructing a core map. Explicit realization must still reproduce its signature. |
| Local and joint simplification | Prepared action, product and overlap rules, plus their conditions | A missing rule leaves a symbolic result. A guarded coefficient retains its conditions. |
| Transformations and property queries | Endpoint compatibility and rules for propagating guarantees | A formal creation operator may act on a basis ket without acquiring a full-space adjoint. |
| Explicit realization | The formal construction for each atom and operation | Compare realized results against the original map tests, including restricted domains. |

For each new optimization, test a supported expression directly, a case
requiring a guard and agreement with a small independent
calculation. Check the layers can still load separately. Measure first
execution and repeated allocations separately for common paths. The
[Bell reduction benchmark](../../benchmark/bell_reduction.jl) includes
both timings.

### Associative quantum expressions

**Decision.** When constructing a quantum sum or product, splice the
operands of any child with the same operation and formalism into the
parent's `.arguments` in written order. When both groupings pass the
endpoint checks, they produce the same flat expression. Keep other
operations intact.

| Input | `.method` | `.arguments` |
| --- | --- | --- |
| `(A * B) * C` or `A * (B * C)` | `*` | `(A, B, C)` |
| `A + (B + C)` or `(A + B) + C` | `+` | `(A, B, C)` |
| `A * (B + C)` | `*` | `(A, B + C)` |
| `adjoint(A * B) * C` for full-domain canonical operators | `*` | `(B', A', C)` |
| `adjoint(A * B; auto=false) * C` | `*` | `(adjoint(A * B; auto=false), C)` |

Flattening preserves factor order and performs no distribution or
adjoint expansion. This convention applies to the associative operations
above. A formalism can introduce other operations with significant
grouping, such as an expansion in a specified channel. A [core
composition](../core/maps/composition.md) still retains its written tree.

### Distinguished quantum function spaces

The canonical layer defines three [structured spaces](../core/structures.md).
Each adds a role to an existing [function space](../core/maps/function_spaces.md).
The role is part of the structure data, so these names are more than
aliases. Their members are ordinary core maps. The
[canonical atoms](expression_runtime.md#what-changes-in-canonical-mechanics)
retain the information needed to construct these maps on request.

| Distinguished space | Underlying complex-linear maps |
| --- | --- |
| `Kets(H)` | $\mathcal B(\mathbb C,H)$ |
| `Bras(H)` | $\mathcal B(H,\mathbb C)$ |
| `Operators(H)` | $\mathrm{End}_{\mathbb C}(H)$ |

Here $\mathcal B(X,Y)$ denotes the [bounded members](../core/algebra/bounded_maps.md) of
$\mathrm{Hom}_{\mathbb C}(X,Y)$. In finite dimensions this includes
every complex-linear map. Membership in `Operators(H)` requires a
complex-linear map defined on all of $H$. Boundedness is optional.
Check it only when a specific rule needs it.

### Normalized kets

**Decision.** For a member of `Kets(H)`, expand `Normalized()` to
`Isometry()` for the standard pairing on $\mathbb C$ and the selected
pairing on $H$. Apply the [declaration rules](../core/interface.md#normalizing-map-declarations)
before comparing symbols. A normalization query on a ket checks
isometry. This shorthand is specific to the ket role.

Writing $v=\psi(1)$, the adjoint of the ket gives

$$
(\psi^\dagger\circ\psi)(z)=\langle v,zv\rangle=z\|v\|^2.
$$

Thus $\|v\|=1$ exactly when $\psi^\dagger\circ\psi=I_{\mathbb C}$.
The reverse product $\psi\circ\psi^\dagger$ projects onto the span
of $v$. For example, in $\mathbb C^2$ the normalized ket for $e_1$
gives a projection that sends $e_2$ to zero. Normalization alone
cannot authorize cancellation to $I_H$.

### Algebra on a common domain

An operator $A:D(A)\to H$ with $D(A)\subsetneq H$ retains its
[explicit domain](../core/domains.md). Applying it to a ket $\psi$
requires $\psi(1)\in D(A)$.

For example, take $D$ to be the finite linear span of number states.
Creation, annihilation and number operators preserve $D$. Their
restrictions belong to $\mathrm{End}_{\mathbb C}(D)$, so sums,
products and commutators on $D$ use the ordinary core laws. In particular,

$$
(a a^\dagger-a^\dagger a)|_D=\mathrm{id}_D.
$$

Here $a^\dagger$ denotes the creation operator restricted to $D$.
This equation gives no extension of the products to all of $H$.
For general operators with different domains, $AB$ acts only on
vectors $x\in D(B)$ for which $Bx\in D(A)$.

### Canonical adjoints

Canonical `adjoint(expr; auto=true)` propagates through sums, negation
and products as the expression is constructed. It conjugates scalar
coefficients, reverses operator order and cancels double adjoints
where the domains permit. For example, `(A * (B + C))'` becomes
`(B' + C') * A'`. The sum stays factored. This operation uses the
expression and its bound adjoint declarations without constructing
a formal map or running a general simplification pass.

Use `adjoint(expr; auto=false)` to keep a single adjoint around a
composite expression. The option is local to the call and retains
declared partners. A restricted domain can prevent propagation even
with the default setting.

Formal realization uses the
[core adjoint](../core/algebra/duals_and_adjoints.md). It exchanges
the ket and bra roles while preserving the formalism. For a vector
$v=\psi(1)$ the resulting bra acts by $\psi^\dagger(x)=\langle v,x\rangle$.
An operator adjoint retains the full operator role only when its domain
is the whole Hilbert space and the endpoints agree.

### Independent systems

For a canonical expression `e`, `domain(e)` and `codomain(e)` describe
the systems at its open ends. A ket takes no system input. An operator
has the same systems at both ends. A scalar has neither inputs nor outputs.
A system whose own space is $\mathbb C$ still counts as a system.

For two realizations of the [charge algebra](algebras_and_families.md#reusing-the-same-declaration),
let `ψ = q1.charge(2) * q2.charge(3)`. A ket must supply every system
of the operator acting on it. A bra must accept every system of the
operator. Multiplication checks these sets by system identity. Equal
dimensions alone do not establish compatibility.

The local action `q1.N * ψ` leaves the second factor unchanged and
simplifies to `2 * ψ`. Both `q1.N * q2.charge(3)` and
`q2.charge(3)' * q1.N` raise `DimensionMismatch` during construction.
The sum `q1.N + q2.N` requires both systems.

Julia passes the factors in `H * k1 * k2` to one multiplication call.
If `H` acts on the two systems supplied by `k1` and `k2`, that call
can check the full state. In `(H * k1) * k2` the inner call fails
before `k2` is available. In `bra * H * ket` both sides must cover
the operator independently. A closed overlap contributes a scalar
and supplies no system to the state.

Within a product, read the factors of each system in their original
order. Actions on independent canonical tensor factors commute. This
rule does not extend to arbitrary spatial regions in a field theory.
The [endpoint examples](../core/constructions/tensor_products.md#5-symbolic-endpoints)
cover sums and overlaps as well. Keeping the local maps separate lets
the wrapper simplify the expression without constructing a joint
Hilbert space. A many-body algebra can itself describe a single system.

For the joint ket `ψ`, `squared_norm(ψ)` simplifies `ψ' * ψ`. A local
expectation `expectation(ψ, q1.N)` inserts the operator on the first
system. The second system contributes its overlap in every term of
the expanded sum. See [joint measurements](hilbert_space_roadmap.md#joint-quantum-measurements)
for the checks required to turn an expectation into a probability.

### Canonical products

An atomic expression reads its role from the distinguished space of
its canonical atom or imported map. Membership in a larger function
space leaves that role intact.
Check the ordered roles, endpoints and conditions in the expression layer.
Explicit realization checks the resulting formal map in core as well.
The following table gives results for complete two-factor
products. Constructing a product leaves its factors available even when
its eventual value is a scalar.

| Left role | Right role | Canonical result for the same $H$ |
| --- | --- | --- |
| Operator | Ket | Ket |
| Bra | Operator | Bra when the composite functional is continuous |
| Operator | Operator | Operator |
| Ket | Bra | Operator (outer product) |
| Bra | Ket | Scalar (overlap, evaluated at $1$) |

Boundedness of the operator suffices for the bra rule. With continuity
unresolved, retain the linear functional without assigning the bra role.

For longer compositions on one system, track the tensor unit and the system as
distinct roles along the path, even when both spaces equal $H=\mathbb C$.
The rightmost factor supplies the input role and the leftmost factor
supplies the output role. Check every intermediate connection. A path
from the unit back to the unit gives a scalar by evaluation at $1$.

**Ket, bra, ket.** Both `(ψ * adjoint(φ)) * χ` and
`ψ * (adjoint(φ) * χ)` store `(ψ, adjoint(φ), χ)`. Read the maps from
right to left to trace their action.

$$
\mathbb C \xrightarrow{\chi} H
\xrightarrow{\phi^\dagger} \mathbb C \xrightarrow{\psi} H
$$

The full product is a ket. Evaluating that ket at $1$ gives

$$
(\psi\circ\phi^\dagger\circ\chi)(1)
=\langle\phi(1),\chi(1)\rangle\,\psi(1).
$$

The inner overlap remains in the chain during construction. Interpreting
`adjoint(φ) * χ` on its own gives the scalar in this equation.

**One-dimensional check.** Take $H=\mathbb C$. All three underlying
spaces coincide. Yet for a bra $b$ and ket $k$, the overlap $(b\circ k)(1)$
is a scalar and the outer product $k\circ b$ is an operator. The roles
distinguish these outcomes even when the two maps have the same name.

### Example — operator action

Let `A` and `ψ` be atomic expressions of type `QExpr{CanonicalQuantumMechanics}`
with underlying values `op` and `state`. Using Julia functions as candidate
operations gives the following representation.

| Expression | `.method` | `.arguments` | Mathematical interpretation |
| --- | --- | --- | --- |
| `A` | `identity` | `(op,)` | $A:\mathcal{H}\to\mathcal{H}$ |
| `ψ` | `identity` | `(state,)` | $\psi:\mathbf{1}\to\mathcal{H}$ |
| `A * ψ` | `*` | `(A, ψ)` | $A\circ\psi:\mathbf{1}\to\mathcal{H}$ |

The composite retains both expressions as children. Its formalism remains
`CanonicalQuantumMechanics`. The formalism tells us how to interpret the
product. With `op.space` equal to `Operators(H)` and `state.space`
equal to `Kets(H)`, the canonical product gives a map in `Kets(H)`.
Ordinary core composition alone assigns no quantum role.

Here `identity` marks an atomic expression and returns its stored value.
It is distinct from the mathematical identity map $\mathrm{id}_{\mathcal{H}}$.
An arbitrary operator and the identity operator can both be atomic.

The [Hilbert space roadmap](hilbert_space_roadmap.md) tests this design
on a symbolic measurement probability.

### Construction and interpretation

The expression supplies its formalism through `QExpr{F}`. A realized
map keeps its distinguished function space. Julia functions such as
`identity`, `+`, `*` and `adjoint` identify the operations. A scalar
coefficient in a canonical product uses the formalism of the expression
it scales. The proposed interface requires explicit translation between
different formalisms.

Use `generate_map` to turn a canonical expression into a core `Map`.
For a path from the tensor unit to itself, `interpret` evaluates the
whole map at $1$. For a path from the system to itself, `interpret`
returns the operator. These two cases remain distinct for $H=\mathbb C$.

For [independent systems](../core/constructions/tensor_products.md#7-generating-one-map)
the exposed endpoints determine which spaces enter the domain and
codomain. For example, `generate_map(q1.N * ψ)` takes a scalar to a
joint vector when `ψ` is a ket on both transmons. Generating
the map leaves each local operator symbolic. Use `simplify` on the
quantum expression or pass local rules when evaluating the core operator.

The [quantum products notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/canonical_roles.ipynb)
compares both groupings of $\psi\phi^\dagger\chi$ and checks the roles
of an overlap and an outer product on $\mathbb C$.

[Back to the overview](../00_overview.md)
