# SymbolicQuantumTheory.jl

[Start with a qubit flip](docs/index.md), then use the [Usage Guide](docs/guide/index.md)
to build quantum expressions or [Core](docs/core/index.md) to explore the
underlying mathematics. The [worked examples](docs/examples/index.md)
walk through calculations from angular momentum to partial traces.
For Hamiltonians, start with [changing frames](docs/guide/frames.md),
then explore the [rotating-wave approximation](docs/examples/rwa.md)
or [Schrieffer–Wolff transformations](docs/guide/effective.md).
The [tunable coupler study](docs/examples/coupler.md) compares both
approximations with a multilevel calculation. The [notebook collection](examples/README.md)
lets you experiment with the calculations interactively.

To preview the VitePress guide, install Julia, Node.js 20 or later and npm.
Run `sh docs/preview.sh` from the repository root and open
[localhost on port 8000](http://127.0.0.1:8000/).
The [build instructions](docs/README.md#build-and-preview-locally) cover
requirements, alternate ports and generating the HTML alone.

## Rebuild status

The rebuild supports symbolic spaces, structure selection, and property
declarations, along with points, map evaluation, argument signatures, and
composition. Local relations support directed rewrites and equality
substitution. Domain checks retain pending requirements for map evaluation
and guarded scalar division. SymbolicUtils rules can match and rewrite
typed expressions. Cartesian products provide ordered factors and
projections, and pullbacks express compatibility between maps with a
common target. Vector spaces and linear map spaces support field-aware
linearity, pointwise operations, and coefficient collection. Inner products,
Hilbert space checks, bounded maps, and symbolic adjoints support guarded
operator identities. The canonical quantum layer tracks kets, bras, and
operators and derives projection measurement probabilities. Scoped
algebra rules describe how maps compose and act on points. Quantum
`@algebra` declarations support general families, eigenfamilies, bases, products, actions,
commutators, formal adjoints, and unitary operators. A declaration binds
one algebra. Its operators, derived expressions, and families are
available as fields, such as `Charge.S`, `Charge.jump`, and
`Charge.charge(2)`. Call a declaration with a name or Hilbert space to
instantiate its rules and members on a new space. The
[simplification notebook](examples/algebra_simplification.ipynb) shows
how a declared operator acts on a ket, inside an overlap and on a joint
state. Each instance prepares its own rules. Labels and assumptions
specific to a calculation are checked when the rules apply.
The [two-transmon notebook](examples/two_transmons.ipynb) uses `*`
for both local composition and independent quantum factors. A ket or
bra must cover every system its operator acts on. A local operator can
act on a joint state. Multiplying `(q1.N + q2.N) * q1.charge(0)` raises
`DimensionMismatch` immediately because the state omits `q2`. The
[core tensor notebook](examples/tensor_actions.ipynb) works through
the same example with explicit maps. Use `V ⊗ W` for a positional
tensor space or `indexed_tensor(:left => V, :right => W)` to identify
factors by label. Reordering labelled inputs preserves their assignments.
The [map generation notebook](examples/generate_map.ipynb) connects
the two calculations. Call `generate_map(q1.N + q2.N)` to construct
one operator on the joint space. Each term leaves the other system
unchanged. For a joint ket `ψ`, `generate_map(ψ)` is a map from the
complex numbers and `ket_vector(ψ)` is its value at one.

For a symbolic calculation, work directly with the ket. The
[joint measurement notebook](examples/joint_measurement.ipynb) measures
one qubit of a Bell pair and checks the correlation between the two.

| Call | Product simplified |
| --- | --- |
| `squared_norm(ψ)` | `ψ' * ψ` |
| `expectation(ψ, A)` | `ψ' * A * ψ` |
| `expectation(ψ, U, A)` | `ψ' * U' * A * U * ψ` |

These products preserve the input scale. For a normalized ket, unitary
evolution `U` and an orthogonal projection `P`, `measurement(ψ, U, P)`
returns both probabilities and the projected ket. The ket retains
its amplitude, so its squared norm gives the probability of that outcome.

In the Bell example, `simplify(result.projected)` displays the amplitude
in front of both kets,

$$
\left(\frac{1}{2}+\frac{\mathrm{i}}{2}\right)
\lvert 0\rangle_{\mathrm{q1}}\,\lvert 0\rangle_{\mathrm{q2}}.
$$

When a scalar result has an exactly zero imaginary part, `simplify` and
`interpret` return its real part. An exact rational with denominator one
becomes an integer, so the flipped joint expectation returns `-1`.

To time the [Bell-state calculation](benchmark/joint_measurement.jl), run
`julia --project=. benchmark/joint_measurement.jl` from the repository
root. It checks the four results and reports median time and allocations
after warm-up. Separate measurements cover the cost of creating a qubit
instance, applying its local operators to individual and joint states,
and raising an angular momentum state with symbolic labels.

Try the [Julia notebooks](examples/README.md) or see the
[implementation plan](plan/implementation.md).

```julia
using SymbolicQuantumTheory

X = Space(:X)
dimension = Property(:dimension, 2)
plane = Space(:X; properties=(dimension,))

@assert X == Space(:X)
@assert plane != X
@assert hasprop(plane, dimension)
```

SymbolicQuantumTheory extends and re-exports `Symbolics.simplify`.
With both packages loaded, call `simplify(expr)` and
[`substitute(expr, replacements)`](#direct-substitution) directly for
symbolic scalars and quantum expressions. The [Kerr notebook](examples/dispersive_kerr.ipynb)
uses both in the same calculation.

## Selecting an algebra formalism

The [integer charge notebook](examples/charge_shift.ipynb) selects
canonical mechanics inside the declaration.

~~~julia
using SymbolicQuantumTheory

@algebra Charge begin
    @formalism CanonicalQuantumMechanics
    @operator N :hermitian
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end

@assert simplify(Charge.S * Charge.charge(2)) == Charge.charge(3)
~~~

Equivalently, use `@algebra Charge{CanonicalQuantumMechanics} begin`
and omit the `@formalism` line. Use a type name available at module
scope. Omit both selectors to use the canonical default for quantum
declarations. Blocks containing only rules over existing objects still
infer the algebra from those objects when no selector is given.

The [angular momentum](examples/angular_momentum.ipynb) and
[harmonic oscillator](examples/harmonic_oscillator.ipynb) notebooks
demonstrate indexed actions and formal adjoints.
For a bosonic mode, use `@derived N = a' * a` with `@eigen N => n`
and declare the raising action directly with `@action a' => …`.
Use `n ∈ ℕ₀` for occupations starting at the vacuum. These rules
describe actions on Fock states. Generating a full Hilbert-space
adjoint with `generate_map(a')` still requires evidence of boundedness.

### Inspecting an algebra

Display an instance to see its operators, state families and rules.
Use `.core` to inspect the underlying map algebra.

~~~julia
q1 = Charge(:q1)
display(q1)
display(q1.core)
~~~

The REPL shows a text summary. Notebooks show centered equations.
Both views leave rule callbacks unevaluated.

### Combining operator properties

Write each property after the operator name. Use `:hermitian` for a
self-adjoint operator and `:unitary` for a unitary one.
For example, the Pauli operators in the
[Hamiltonian frames notebook](examples/hamiltonian_frames.ipynb)
are their own adjoints and inverses.

~~~julia
@algebra Pauli begin
    @operator X :unitary :hermitian
    @operator Z :hermitian :unitary
end

@assert simplify(Pauli.X') == Pauli.X
@assert simplify(Pauli.X * Pauli.X) == operator(identitymap(Pauli.space))
~~~

Property order is immaterial. Existing declarations such as
`@unitary S`, `@hermitian N` and `@unitary @hermitian X` still work.

### Parameterized operators

An operator family takes scalar arguments. Each call returns an operator
on that algebra instance. In the [coherent state notebook](examples/coherent_states.ipynb),
`Boson.D(α)` displaces a mode by a complex amplitude `α`. A coherent
state is a normalized eigenstate of the annihilation operator. Distinct
coherent states can overlap.

~~~julia
using SymbolicQuantumTheory

@algebra Boson begin
    @operator a
    @operator D(α) :unitary
    @adjoints D(α) => D(-α)

    @basis fock(n ∈ ℕ₀) begin
        @action a => sqrt(n) * fock(n - 1)
    end

    @eigenfamily coherent(β ∈ ℂ) begin
        @normalized
        @eigen a => β
        @action D(α) => exp((α * conj(β) - conj(α) * β) / 2) * coherent(α + β)
    end

    @identity coherent(0) == fock(0)
end

@assert simplify(Boson.D(2im) * Boson.fock(0)) == Boson.coherent(2im)
@assert simplify(Boson.a * Boson.coherent(2im)) == 2im * Boson.coherent(2im)
~~~

The action takes `α` from the operator and `β` from the ket. The
vacuum identity lets either family's rules act on that state. It
leaves all other labels distinct.

For a symbolic complex amplitude, use `@variables α::Complex` from
Symbolics. A call such as `substitute(Boson.D(α), α => 2im)` changes
the amplitude and keeps the same algebra instance. See the
[displacement product law](plan/quantum/algebras_and_families.md#displacements-and-coherent-states)
for the phase of two successive displacements.

### Taking adjoints

For canonical quantum expressions, `ψ'` is shorthand for
`adjoint(ψ; auto=true)`. It conjugates scalar coefficients, takes the
adjoint of each summand and reverses the order of operator products.
Products of sums stay factored.

~~~julia
q1 = Charge(:q1)
ψ = (q1.charge(2) + q1.charge(0)) / 2
ψ'                         # (⟨2| + ⟨0|) / 2
adjoint(ψ; auto=false)     # keep the dagger on the whole expression
~~~

The [charge notebook](examples/charge_shift.ipynb) shows both displays.
The flag applies to one call. Declared adjoint pairs still apply with
`auto=false`, and `simplify` can propagate the held adjoint later.
For operators with restricted domains, `ψ'` keeps the outer dagger when
reversing a product could change its domain.

## General kets and basis states

Use a Hilbert space for a general ket and an algebra instance to select
a declared basis. The [two-basis example](examples/multiple_bases.ipynb)
uses the same operator in two different bases on one qubit.

~~~julia
using SymbolicQuantumTheory

@algebra Qubit begin
    @operator Z
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
    end
    @basis x(n ∈ 0:1) begin
        @action Z => x(1 - n)
    end
end

ψ = ket(:ψ, Qubit.space)
@assert ket(0, Qubit; basis=:z) == ket((0,), Qubit; basis=:z) == Qubit.z(0)
@assert simplify(Qubit.Z * Qubit.z(0)) == Qubit.z(0)
@assert simplify(Qubit.Z * Qubit.x(0)) == Qubit.x(1)
@assert simplify(Qubit.Z * ψ) == Qubit.Z * ψ
~~~

The keyword form calls the named constructor, including its label checks.
For an independent instance `q1 = Qubit(:q1)`, use `ket(0, q1; basis=:z)`
or `q1.z(0)`. For several labels, `ket((j,m), AngularMomentum; basis=:jm)`
calls `AngularMomentum.jm(j,m)`.

In notebook output, the subscript identifies the system. When the
algebra has multiple bases, a parenthesized superscript identifies
the basis. For example, `q1.z(0) * q1.x(1)'` displays as

$$
\lvert 0\rangle_{\mathrm{q1}}^{(\mathrm{z})}\,
\langle 1\rvert_{\mathrm{q1}}^{(\mathrm{x})}.
$$

**Migration.** A bare tuple such as `ket((0,), Qubit.space)` now names a
general indexed ket. Use `Qubit.z(0)` to apply the declared basis laws.
Overlaps between different bases stay symbolic until their values are
known.

## State families and degeneracy

Use `@family` for labelled kets, `@eigenfamily` for nonzero kets with
eigenvalue equations, and `@basis` for a complete orthonormal family.
In the [eigenfamilies notebook](examples/eigenfamilies.ipynb), two
states can have the same energy. Their labels alone tell us nothing
about their overlap.

~~~julia
using SymbolicQuantumTheory

@algebra Spectrum begin
    @operator H :hermitian
    @eigenfamily level(E ∈ 1:2, r ∈ 1:2) begin
        @eigen H => E
    end
end

v = Spectrum.level(2, 1)
@assert simplify(Spectrum.H * v) == 2 * v
@assert simplify(v' * Spectrum.level(1, 1)) == 0
simplify(v' * Spectrum.level(2, 2))  # Unknown overlap within one energy level
~~~

`:hermitian` declares a self-adjoint operator. This is why different
energies imply orthogonality here. Add `@normalized` inside the family
block to give each ket unit norm, or `@orthonormal` to also declare
that distinct labels are orthogonal. Both leave completeness open.

## Changing basis

Use `basis_change(target, source)` to get a matrix whose columns
express the source states in the target basis. Continuing with `Qubit`
above, choose a common phase for the two `x` states so that all
coefficients are exact complex rationals.

~~~julia
a = (1 // 2) + (1 // 2) * im
Q = with_overlaps(Qubit, :z, :x, [a a; a -a])

@assert simplify(Q.z(0)' * Q.x(1)) == a
@assert simplify(Q.x(1)' * Q.z(0)) == conj(a)

v_z = change_basis([1, 0], Q.z, Q.x)
@assert v_z == [a, a]
@assert change_basis(v_z, Q.x, Q.z) == [1, 0]
~~~

`with_overlaps` returns a new instance. The original `Qubit` still
leaves the overlap symbolic. Use `overlap_matrix(Qubit.z, Qubit.x)`
to inspect unknown entries. The [basis change notebook](examples/basis_change.ipynb)
works through a complex example with the `z` and `y` bases.

## Operator matrices

`operator_matrix(Qubit.Z, Qubit.z)` gives `[1 0; 0 -1]`. For a basis
with infinitely many states, choose the labels to keep. Their order
sets both the rows and the columns of the returned Julia matrix.

~~~julia
using SymbolicQuantumTheory

@algebra Charge begin
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @action S => charge(n + 1)
    end
end

T = operator_matrix(Charge.S, Charge.charge; labels=-1:1)
@assert T == [0 0 0; 1 0 0; 0 1 0]
@assert (T' * T)[end, end] == 0
@assert operator_matrix(Charge.S' * Charge.S, Charge.charge; labels=-1:1)[end, end] == 1
~~~

The shift takes `charge(1)` to `charge(2)`, outside the chosen labels.
The last column of `T` is therefore zero. In `S' * S` the state returns
to `charge(1)` before the cutoff applies.

Use `rows` and `cols` for different output and input labels. For example,
`operator_matrix(Charge.S, Charge.charge; rows=0:2, cols=-1:1)` gives the identity
matrix because each output label is one above its input label.

For independent systems, give one range per system. The first varies
slowest. The following matrix uses the six states `(-1, 0)`, `(-1, 1)`,
`(0, 0)`, `(0, 1)`, `(1, 0)` and `(1, 1)` in that order.

~~~julia
q1, q2 = Charge(:q1), Charge(:q2)
M = operator_matrix(q1.S * q2.S', (q1.charge, q2.charge); labels=(-1:1, 0:1))
@assert size(M) == (6, 6)
@assert M[3, 2] == 1  # (-1, 1) → (0, 0)
~~~

A family with two indices also accepts a range per index. To choose
specific pairs, use a vector such as `labels=[(0, 0), (1, -1), (1, 0)]`.
See [operator matrices](examples/operator_matrices.ipynb) and the
[charge cutoff](examples/charge_cutoff.ipynb).

## Ordered algebra

Use `expand` to distribute products and `collect_coefficients` to
combine repeated terms. For operators on one system, `A * B` and
`B * A` retain their own coefficients.

~~~julia
using SymbolicQuantumTheory

@algebra Ops begin
    @operator A B C
end

square = expand((Ops.A + Ops.B) * (Ops.A + Ops.B))
@assert square == Ops.A*Ops.A + Ops.A*Ops.B + Ops.B*Ops.A + Ops.B*Ops.B
ab, ba = Ops.A * Ops.B, Ops.B * Ops.A
@assert collect_coefficients(ab + ba + ab) == 2*ab + ba
@assert anticommutator(Ops.A, Ops.B) == ab + ba

@assert factor_left(ab + Ops.A*Ops.C) == Ops.A * (Ops.B + Ops.C)
@assert factor_right(ba + Ops.C*Ops.A) == (Ops.B + Ops.C) * Ops.A
~~~

`expand` checks the size of the result before distributing. Its
default limit is 4,096 terms. Set `max_terms` to change that limit.
For a restricted operator `R`, distributing `R * (ψ + ϕ)` can introduce
new requirements on `ψ` and `ϕ`. If the domain conditions would change,
the expression stays intact.

### Direct substitution

Use `substitute(expr, from => to)` to replace every matching occurrence
in a canonical quantum expression. For example, to try a different
operator model, replace `n` by `a + a'` on an oscillator space.

~~~julia
using SymbolicQuantumTheory
using Symbolics: @variables

@variables g
@algebra Source begin
    @operator n :hermitian
end
@algebra Mode begin
    @operator a
end
H = g * Source.n * Source.n
model = substitute(H, Source.n => Mode.a + Mode.a')
position = Mode.a + Mode.a'
@assert model == g * position * position
@assert substitute(H, Dict(Source.n => position, g => 2)) == 2 * position * position
~~~

The result stays factored. Substitution requires no matrix representation
or boundedness assumption about `a`.
Dictionary entries apply simultaneously to the original expression.
In a flat sum or product, the search runs left to right and takes the
longest match starting at each position. For instance, `A * B => C`
changes `A * B * A * B` to `C * C` and leaves `B * A` alone.

When changing spaces, replace the state in the same call if it also
needs to move to the new space. A state missing an operator's system
raises `DimensionMismatch`. Other operators stay on their original systems.
The [substitution notebook](examples/substitution.ipynb) compares the
vacuum matrix elements and shows how to move an operator and a ket together.

### Substitution using an equation

To use an equation in one calculation, supply it in `Relations`.
`substitute(expr, from, to, scope)` replaces one occurrence and returns the scope for the
next step. For a directed rule, call `rewrite_once`. Both match a
contiguous group of terms or factors in written order, even when
independent systems allow equivalent orderings.

~~~julia
scope = extend(Relations(), Equation(ab, Ops.C))
changed, local_scope = substitute(ab * Ops.A, ab, Ops.C, scope)
@assert changed == Ops.C * Ops.A
@assert first(rewrite_once(ab * Ops.A, RewriteRule(ab, Ops.C))) == Ops.C * Ops.A
~~~

The [ordered algebra notebook](examples/ordered_algebra.ipynb) checks
the expanded and factored expressions against exact qubit matrices.

## Ordering operators

Give `order_operators` the generators in the order you want from left
to right. The charge shift obeys $[N,S]=S$, so each time `N` moves
past `S` it contributes a correction.

~~~julia
using SymbolicQuantumTheory

@algebra ChargeOrder begin
    @operator N
    @operator S :unitary
    @commutators begin
        [N, S] => S
    end
end

order = (ChargeOrder.S, ChargeOrder.N)
@assert order_operators(ChargeOrder.N * ChargeOrder.S, order) ==
    ChargeOrder.S * ChargeOrder.N + ChargeOrder.S

report = order_operators(ChargeOrder.N * ChargeOrder.N * ChargeOrder.S, order; trace=true)
@assert report.expression == ChargeOrder.S * ChargeOrder.N * ChargeOrder.N +
    2 * ChargeOrder.S * ChargeOrder.N + ChargeOrder.S
@assert isempty(report.unresolved)
first(report.steps)
~~~

Use `@products` with `anticommutator(B, A) => 0` for an exchange
that changes the sign. Without an applicable law, an inverted pair
on one system stays in place and appears in `report.unresolved`.
An ordinary `Equation` supplies no exchange direction. Unlisted
operators keep their positions. The [ordering notebook](examples/operator_ordering.ipynb)
checks the charge calculation on selected states.

## Indexed sums and resolutions of identity

`resolution` builds the sum of the selected rank-one projectors. A
complete finite `@basis` gives a resolution of the identity. Use
`trace=true` to see which basis and labels justify the result.

~~~julia
using SymbolicQuantumTheory

@algebra SpinBasis begin
    @operator X Z
    @basis z(n ∈ 0:1) begin
        @action X => z(1 - n)
        @eigen Z => 1 - 2n
    end
end

full = resolution(SpinBasis.z; trace=true)
@assert full.kind === :identity
@assert operator_matrix(SpinBasis.X * full.expression * SpinBasis.Z, SpinBasis.z) ==
    operator_matrix(SpinBasis.X * SpinBasis.Z, SpinBasis.z)

P = resolution(SpinBasis.z; labels=[1])
@assert operator_matrix(P, SpinBasis.z) == [0 0; 0 1]
~~~

Use `sum(expr, index, domain)` to hold a symbolic sum. Declare the
index with `@variables` so the same variable can appear in the expression.
Even a finite domain stays unevaluated until `expand` materializes
the terms in label order. For dependent indices, each later domain
can use the earlier labels. Julia's usual `sum(values)` is unchanged.

~~~julia
using Symbolics: @variables
@variables n w

held = sum(SpinBasis.z(n) * SpinBasis.z(n)', n, 0:1)
@assert expand(held) == full.expression
@assert expand(rename_index(held, :n => :k)) == full.expression

weighted = sum(w * SpinBasis.z(n), n, 0:1)
@assert expand(substitute(weighted, Dict(w => n))) == n * SpinBasis.z(0) + n * SpinBasis.z(1)

@algebra Multiplets begin
    @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
end
@variables j m
states = sum(Multiplets.jm(j, m), (j, m), (0:1, j -> -j:j))
@assert expand(states) == Multiplets.jm(0, 0) + Multiplets.jm(1, -1) +
    Multiplets.jm(1, 0) + Multiplets.jm(1, 1)
~~~

The replacement `n` stays free because the sum has already bound its
own `n`. Use `free_indices` to inspect unbound labels. A variable
can tie labels together across systems. For instance, `sum(a.z(n) * b.z(n), n, 0:1)`
pairs equal labels on two qubits. Use two distinct variables to sum
over all four combinations. The order of the arguments to `jm(j, m)`
determines which label denotes total angular momentum and which denotes
its component.

Within an orthonormal family, `simplify(z(n)' * z(j))` gives the
Kronecker delta `delta(n, j)`. A sum can contract that delta when the
surviving label belongs to the summed domain. For example,
`simplify(sum(z(n)' * z(1), n, 0:1))` returns one without generating
individual terms.
For a free label `j` declared with `@variables j`, supply
`Assumption(j, IndexMembership(0:1))` through `Relations` if membership
is known. The [identity resolution notebook](examples/identity_resolution.ipynb)
demonstrates the contraction.

Both `expand` and `resolution` accept `max_terms`, which defaults to 4,096.
For integer charge, `resolution(Charge.charge)` stays formal.
`resolution(Charge.charge; labels=-1:1)` projects onto three states.

## Traces and density operators

For a core linear endomorphism `M`, `tr(M)` is a formal scalar in the
map's field. On an indexed tensor, `ptrace(M, :right)` is a formal map
on the remaining keys. Both work without choosing a basis. Use
`domain_conditions` to inspect unresolved existence conditions.
See [formal traces of linear maps](examples/core_trace.ipynb).

Quantum expressions use their formalism's own trace rules.
Declare `@trace Z = 0` inside `@algebra` to make `tr(Z)` return zero
immediately. The rule applies to the entire operand. It leaves `Z`
unchanged in `tr(Z * Z)` and in products acting on states.

Without an exact declaration, `tr(A)` returns the symbolic sum

$$
\sum_{i\in\mathcal I}\langle i|A|i\rangle .
$$

You can pass this sum directly to `free_indices` or `rename_index`.
`simplify` applies algebraic identities without iterating the basis.
Use `expand` to list the terms of a finite sum. For the qubit above,
`simplify(expand(tr(Z)))` gives zero. To inspect the diagonal in a
particular basis even when a trace rule applies, write
`sum(z(n)' * Z * z(n), n, 0:1)`.

The index set can stay abstract. A complete eigenbasis counts every
state, including degenerate ones. `Spec(A)` denotes the formal spectrum,
which a single `@eigenfamily` may cover only in part.

To study a cutoff, take the trace of the selected matrix,
as in `tr(operator_matrix(Z, z; labels=[1]))`. This gives $-1$ for
the one-dimensional compression. A cutoff on an infinite basis cannot
establish convergence of the full trace.

`density(ψ)` builds `ψ * ψ'` for a normalized ket. For an operator,
`density(ρ)` returns the original expression once positivity and unit
trace are established. For example, `ρ = (density(z(0)) + density(z(1))) / 2`
is the maximally mixed qubit state. Omitting the division gives a
positive operator with trace two. Use `density_conditions(ρ)` to inspect
unresolved requirements before supplying justified evidence through
`relations`. See [traces and density operators](examples/finite_trace.ipynb).

To keep the first qubit of a Bell pair, use `ptrace(ρ, q2)`. The argument
names the system to **trace out**. Use `ptrace(ρ, (q2, q3))` to remove
several systems. Tracing every system gives `tr(ρ)`.

In the [Bell reduction notebook](examples/bell_reduction.ipynb),
`ρᵦ = ptrace(ρ, a.space)` leaves qubit `b`. The printer groups the
common coefficient and keeps the label of the surviving system.

$$
\frac{1}{2}\left(
\lvert 0\rangle_{\mathrm{b}}\,\langle 0\rvert_{\mathrm{b}} +
\lvert 1\rangle_{\mathrm{b}}\,\langle 1\rvert_{\mathrm{b}}
\right)
$$

Calling `simplify(ρᵦ)` gives $\frac{1}{2}\mathrm{I}_{\mathrm{b}}$
because the two projectors cover a complete orthonormal basis.

## Purity and entropy

The [mixed-state example](examples/mixed_state_statistics.ipynb) compares
a Bell pair and an equal mixture of $|00\rangle$ and $|11\rangle$.
They have identical single-qubit marginals.

| State | `purity(ρ)` | `entropy(ρ)` in bits |
| --- | ---: | ---: |
| Bell pair | 1 | 0 |
| Incoherent mixture | 1/2 | 1 |
| Either qubit alone | 1/2 | 1 |

`purity(ρ)` contracts $\operatorname{tr}(\rho^2)$ using the same rules
as `tr`. It expects a density operator. Use `density` to check one.
`entropy(ρ; base=2)` recognizes normalized projectors, orthogonal
mixtures and normalized finite identities. Zero eigenvalues contribute
zero. To diagonalize explicitly, use `entropy(ρ; basis=(a.state, b.state))`.
This route checks Hermiticity, positivity and trace one numerically.

## Hamiltonian transformations

For $|\phi\rangle=U|\psi\rangle$, the Hamiltonian in the new frame is

$$
H'=UHU^\dagger-i\hbar U\,\partial_t(U^\dagger).
$$

The [frame guide](docs/guide/frames.md) follows a qubit with
$U(t)=e^{i\omega t\hat N}$. The second argument takes a state back to
the lab, so pass `U'` and its derivative.

| Call | Result |
| --- | --- |
| `transform(A, U')` | $UAU^\dagger$ |
| `frame_transform(H, U'; derivative=dU', hbar=ħ)` | $UHU^\dagger-i\hbar U\,\partial_t(U^\dagger)$ |
| `lie_transform(A, S; order=2)` | $A+[S,A]+\tfrac12[S,[S,A]]$ |

Here `dU` is the derivative of `U` at the same time. Omit the derivative
for a static frame. See the [exact frame example](examples/hamiltonian_frames.ipynb).
For a finite Hermitian `H`,
`spectral_function(E -> exp(-im * t * E), H, basis)` constructs the
evolution operator in units where $\hbar=1$. This explicit numerical
path diagonalizes a `ComplexF64` matrix and returns a `QExpr`.

### Inspecting commutator closure

For $U=e^S$ with $S^\dagger=-S$, the commutators of $S$ with $A$
determine how $UAU^\dagger$ changes. If $[S,A]=\lambda A$, the
answer is $e^\lambda A$. This includes $\lambda=0$, when $A$ stays
unchanged.

Use `commutator_closure(S, A)` to see which operators appear under
repeated commutation. For a closed result, column $j$ of `result.matrix`
expresses $[S,B_j]$ in the order given by `result.operators`. The vector
`result.coordinates` expresses $A$ in that same order. The calculation
works directly from the algebra. A result with `status == :inconclusive`
reports why the search stopped in `result.reason`.

The [commutator closure notebook](examples/commutator_closure.ipynb)
follows a rotation with $S=-i\theta Z/2$. The first two commutators of
$X$ give $\theta Y$ and $-\theta^2 X$. Every further commutator repeats
this pattern, so `simplify(exp(S) * Spin.X * exp(-S))` gives
$\cos(\theta)X+\sin(\theta)Y$ at any angle, including zero.

A series can also end on its own. For a boson with $[a,a^\dagger]=I$
and $S=\alpha a^\dagger-\bar\alpha a$, the first commutator gives
$-\alpha I$ and the next vanishes. The exact result is $a-\alpha I$.
If the package cannot prove a supported formula, the product stays
symbolic. Use `lie_transform` for an explicit cutoff.

For an example where the series continues, take the squeezing generator
$S=r(a^2-(a^\dagger)^2)/2$. Each commutator swaps $a$ and $a^\dagger$
and multiplies by $r$. Summing the even and odd powers gives
$e^S a e^{-S}=a\cosh(r)+a^\dagger\sinh(r)$. The
[frame guide](docs/guide/frames.md#exact-squeezing) works through the
calculation using just the oscillator commutator.

When several terms cancel, the search can follow the whole operator
through successive commutators. In that case an entry of
`result.operators` can itself be a sum. The search also checks any
division needed to obtain a formula. If you know a parameter is nonzero,
you can supply that fact through `Relations` for the current calculation.

### Supplying a generator

For $U=e^S$, pass the anti-Hermitian generator directly. The
[frame guide](docs/guide/frames.md) uses $S=i\omega t N$.
With $H=101N$ and $\hbar=1$, `transform(H; generator=S)` gives
$101N$. The call `frame_transform(H; generator=S, time=t)` gives
$(101-\omega)N$ because it includes the motion of the frame.

The exact moving-frame calculation checks $[S,\dot S]=0$ before
adding $i\hbar\dot S$. Use `time=t` to differentiate the scalar
coefficients of fixed operators or supply `derivative=dS` instead.
When the commutator is nonzero or unknown, supply the derivative
of the inverse unitary to the positional API or request a series.

For a series in `g`, supply both `parameter=g` and `order` and choose a
generator that vanishes at `g=0`. The [generator example](examples/generator_frames.ipynb) uses real
symbolic variables `g` and `t`. Here `X` and `Z` are Pauli observables.

~~~julia
S = im * g * t * Z
Hframe = frame_transform(X; generator=S, parameter=g, order=2, time=t)
Xframe = transform(X; generator=S, parameter=g, order=2)
~~~

Both results keep terms through $g^2$. Only the Hamiltonian includes
the connection, which contributes $-gZ$ here in units where $\hbar=1$.
A generator containing $g^2 S_2$
also contributes $g^2[S_2,H]$ at second order. Use `lie_transform`
when the desired cutoff counts nested commutators.

### Solving for a generator

The [dispersive pair](examples/dispersive_pair.ipynb) uses a static
Schrieffer–Wolff transformation on $H_0+gV$. The same generator
transforms a local observable.

~~~julia
result = schrieffer_wolff(H0, V; basis=(a.z, b.z), parameter=g, order=2)
Heff = result.effective_hamiltonian
Zeff = transform(a.Z, result)
replayed = frame_transform(H0, V, result)
~~~

`frame_transform(H0, V, result)` applies the solved frame to
$H_0+gV$ using the stored parameter and order. For symbolic `g`,
`frame_transform(H0 + g*V, result)` also works.

For the finite calculation choose a complete orthonormal basis in
which `H0` is diagonal. By default each state
forms its own block. For example, `blocks=(1, 2, 2, 3)` keeps the
middle two states together in the selected order. A coupling between
different blocks requires a provably nonzero energy gap. The result
retains all blocks. See the [derivation and limits](plan/quantum/hamiltonian_transformations.md).

### Working directly from commutators

Omit `basis` to solve from the bound algebras. In the
[two-mode example](examples/algebraic_exchange.ipynb), the exchange
$T=a_x^\dagger a_y$ has gap $\Delta=E_a-E_b$. The solver derives
$[H_0,T]=\Delta T$ from the local number and ladder commutators.

~~~julia
H0 = Ea * x.N + Eb * y.N
T = x.create * y.a
V = T + T'
facts = extend(Relations(), Assumption(Ea - Eb, Nonzero()))
sw = schrieffer_wolff(H0, V; parameter=g, order=2, relations=facts)
~~~

Through second order this gives

$$
H_{\mathrm{eff}}=H_0+\frac{g^2}{E_a-E_b}(N_x-N_y).
$$

The static solver supports orders one through four. The default
algebraic calculation keeps zero-gap transitions. If the gap is
unknown, provide a justified nonzero assumption or choose which
quantum numbers to preserve. For example,
`conserve=(x.N + y.N,)` keeps excitation exchange while allowing the
solver to remove pair creation and annihilation. Every eliminated
transition must have a provably nonzero gap. The symbolic calculation
uses no oscillator cutoff.

### Rotating frame and rotating-wave approximation

For a transition with `[N, raise] = raise` and `lower = raise'`,
take $\hbar=1$ and a drive close to resonance. The
[rotating-frame notebook](examples/rotating_frame_rwa.ipynb) defines
the algebra and checks the resulting two-level matrix.

~~~julia
@variables t
ω = 100
H = 101N + 2cos(ω*t) * (raise + lower)
Hrot = rotating_frame(H, ω*N; time=t)
Hrwa = rwa(Hrot; time=t)
~~~

The exact rotation gives detuning $101-100=1$ and keeps the
counter-rotating terms at $\pm200$. The default RWA keeps only the
static part, `N + raise + lower`. Inspect both parts with
`rwa(Hrot; time=t, report=true)`, or keep slow harmonics with
`cutoff` in angular-frequency units. Choosing a physically appropriate
cutoff is up to the caller.

### Driven and occupation-dependent shifts

[Driven SW](examples/driven_sw.ipynb) takes
`schrieffer_wolff(H0, V; time=t, parameter=g)`. An operator with
energy gap $\Delta$ and phase $e^{-i\nu t}$ has divisor
$\Delta-\hbar\nu$. The default algebraic split keeps exact resonances.
The solver carries all harmonics through the requested order. Use
integer, rational or symbolic coefficients to avoid roundoff in the
exact cancellation checks.

For a [static Kerr oscillator](examples/dispersive_kerr.ipynb), use
`schrieffer_wolff(H0, V; occupation=(basis=mode.number, levels=(0, 2)))`.
The solver follows the ladder actions to include virtual levels such
as 3 in the shift of level 2. The result describes a finite calculation
around the requested levels. It makes no assertion about the full
infinite ladder.

## Maps in notebooks

Displaying a map gives its signature. Use `diagram` to follow the
arrows and `structure_diagram` to inspect the mathematical objects.

```julia
using SymbolicQuantumTheory

X, Y, Z = Space.((:X, :Y, :Z))
f, g = Map(:f, X, Y), Map(:g, Y, Z)
h = g ∘ f
```

| Notebook input | Result |
| --- | --- |
| `h` | $g\circ f\colon X\to Z$ |
| `diagram(h)` | $X\xrightarrow{f}Y\xrightarrow{g}Z$ |
| `structure_diagram(h)` | A graph of the composite, its factors and their spaces |

Pass a point to `diagram(h, Point(X, :x))` to follow its images.

$$
\begin{array}{ccccc}
X & \xrightarrow{f} & Y & \xrightarrow{g} & Z \\
x & \mapsto & f(x) & \mapsto & g(f(x))
\end{array}
$$

The [map diagrams notebook](examples/map_diagrams.ipynb) shows how
to compare two paths, draw a pullback square and inspect a quantum
expression with `diagram(expr)`. Notebooks show quantum expressions,
map signatures and LaTeX diagrams as centered equations by default.
Display `expr` directly for Dirac notation or `generate_map(expr)` for
the map signature. In notebook equations, a hat marks the operator
symbol. For example, `Boson.D(α)` appears as $\hat{\mathrm{D}}(\alpha)$
and `q1.N` as $\hat{\mathrm{N}}_{\mathrm{q1}}$. Plain text keeps the
original names.

### Looking inside a space

For `q1 = Charge(:q1)`, the subscript in $\mathcal H_{\mathrm{q1}}$
names the system. The space at either end of `generate_map(q1.N)`
is `q1.space`. The [structure notebook](examples/diagram_structure.ipynb)
shows how to inspect that space without choosing a basis.

```julia
H = HilbertSpace(:q1)
N = generate_map(operator(:N, H))
structure_diagram(N)
structure_diagram(H; depth=:full)
structure_diagram(Point(H, :x))
```

In IJulia, the default structure view supplies a Mermaid graph and a
plain-text outline. The optional IJulia extension registers the graph
format automatically. To use the diagram in a Markdown document, put
the result of `mermaid(structure_diagram(N))` in a fenced Mermaid block.
See [shared spaces](examples/structure_graphs.ipynb) for a pullback and
a pair of independent systems. The [notebook guide](examples/README.md#map-diagrams)
includes an offline HTML export command that selects the outline.

| Option | What it shows |
| --- | --- |
| `depth=0` | The starting object |
| `depth=1` | Immediate relationships, such as a map's endpoints |
| `depth=2` (default) | The next layer, including the structure of those endpoints |
| `depth=:full` | Successive underlying spaces and their operations |
| `properties=true` | Established guarantees, including those in the supplied relations |
| `backend=:outline` | An indented view of the same structure |

### TikZ diagrams

The default path display uses MathJax. To draw a commutative
square with TikZ, select the renderer on that diagram.

```julia
square = diagram(N; law=:addition, backend=:tikz)
display(square)
```

Use `law=:scalar_multiplication` to draw the other linearity square.
Both require evidence that the map is linear. The TikZ renderer uses
a local TeX installation with `tikz-cd`, `standalone`, `latex` and
`dvisvgm` to produce an SVG. Call `tikz(square)` to get the LaTeX
source without compiling it. To reuse the source in a document, load
`tikz-cd`, `amsmath` and `amssymb`.

## Legacy V1 examples

The examples below describe the API in [V1](V1/).

A Julia prototype for symbolic quantum algebra with validated input/output spaces,
explicit binary multiplication groups, Symbolics scalar coefficients, and native
SymbolicUtils rewrite rules.

```julia
using SymbolicQuantumTheory
H = HilbertSpace(:spin; dimension=2, algebra=pauli_algebra())
s = operators(H)
@assert s.sx*s.sx == identityoperator(H)       # cheap constructor rule
@assert simplify(s.sx*s.sy) == im*s.sz        # explicit simplification
ψ = ket(:ψ, H)                              # normalized, not an orthogonal basis
φ = ket(:φ, H)
z = ψ' * φ                                 # unknown complex Symbolics scalar
@assert H in scope(z)                        # operands retained, no name registry
```

State families are callable. Bind a custom family once to reuse its states,
or declare eigenvalues directly on an individual ket.

```julia
using SymbolicQuantumTheory
h = HilbertSpace(:mode; algebra=canonical_algebra())
o = operators(h)
ψ = eigenfamilies(h).number(3)
H = o.x^2 + o.p^2
energy = EigenFamily(H; name=:energy, eigenvalue=n -> 2n + 1)
@assert simplify(H * energy(2)) == 5 * energy(2)
χ = ket(:χ, h; eigenvalues=(H => 5,))
@assert simplify(H * χ) == 5χ
```

Use `@algebra` to declare generators, relations, and state families together.
For a transmon, the two directed charge translations are adjoints of each
other. Their average is the Josephson operator `jump`.

```julia
using SymbolicQuantumTheory

@algebra transmon operators=o begin
    @generators charge shift_plus shift_minus
    @adjoints begin
        charge => charge
        shift_plus => shift_minus
    end
    @invertible shift_plus shift_minus
    @commutation_rules begin
        [o.charge, o.shift_plus] => o.shift_plus
        [o.charge, o.shift_minus] => -o.shift_minus
    end
    @product_rules begin
        o.shift_plus * o.shift_minus => 1
        o.shift_minus * o.shift_plus => 1
    end
    @eigenfamily charge(n::Int) begin
        orthogonal = true
        o.charge * charge(n) => n * charge(n)
        o.shift_plus * charge(n) => charge(n + 1)
        o.shift_minus * charge(n) => charge(n - 1)
    end
    @derived begin
        jump = (o.shift_plus + o.shift_minus) / 2
    end
end

q1 = HilbertSpace(:q1; algebra=transmon)
o = operators(q1)
charge_ket = eigenfamilies(q1).charge
@assert commutator(o.charge, o.shift_plus) == o.shift_plus
@assert simplify(expand(o.jump * charge_ket(0))) == (charge_ket(1) + charge_ket(-1)) / 2
```

Each Hilbert space using `transmon` gets its own bound charge family.
The [custom algebra guide](docs/src/custom_algebras.md) explains declaration
sections and rule reuse. The [family extension guide](docs/src/family_extensions.md)
covers standalone `@eigenfamily` declarations and the `EigenFamily` constructor
for use with existing algebras. The [transmon notebook](examples/transmon_from_scratch.ipynb)
derives the Hamiltonian action and computes the low-energy spectrum.

Run the tests with `julia --project=. test/runtests.jl`.
For interactive examples, choose a topic from the [notebook index](examples/README.md).
Start an IJulia kernel in the examples directory or repository root and run that
notebook in order. Its first code cell activates the project.
Install the project dependencies with `julia --project=. -e 'using Pkg; Pkg.instantiate()'`
if they are not already available.
The checked dependency baseline is Symbolics 7.46.0, SymbolicUtils 4.51.0,
TermInterface 2.0.1; integration was tested with Julia 1.13.2.

See [semantics and API](docs/src/semantics.md), [implementation status](docs/development/implementation.md),
and [runnable examples](examples/). This prototype has no general numerical quantum-state backend,
general symbolic positivity proofs, superoperators, full continuum analysis,
or QuantumDevices migration layer.

For one continuous quantum degree of freedom, use `ContinuousSpace(:oscillator)`.
Its `operators` supply `a,adag,n,x,p`; `rewrite(expr; basis=:ladder)` or
`rewrite(expr; basis=:quadrature)` substitutes the declared operator-basis definitions. Call `expand` separately
when algebraic reduction is wanted. Number, generalized position/momentum, and coherent
states are demonstrated in [the continuous-space example](examples/algebra_and_states.ipynb).

Shared source and tests are organized by purpose: `algebra/`, `spaces/`,
`qexpression/`, `states/`, `indices/`, `operations/`, `series/`, and `perturbation/`.
Concrete operator and state definitions live together under `src/families/`.
See the [project guide](docs/development/project_guide.md) for file ownership and
the [family extension guide](docs/src/family_extensions.md) for adding a family.

Types use capitalized names (`QExpr`, `Algebra`, `HilbertSpace`); factories use
lowercase names (`operator`, `ket`, `density`, `pauli_algebra`). Both `ket` methods
share one internal construction path. Specialized state factories are
`fock_state`, `position_state`, `momentum_state`, and `coherent_state`.
`density` is an ordinary operator with assumptions.

Quantum expressions now display as mathematical text in the terminal and LaTeX
in compatible notebooks. Use `display(expr)` or `Latexify.latexify(expr)`; see
[mathematical display](docs/src/display.md). Product grouping remains explicit.

Analytic tools include commutators, local `power_series` expansions, and static
`schrieffer_wolff` block diagonalization built on general exponential conjugation.
Block maps and generator solvers are extensible; `transform(A,result)` applies the
same generator to drives and observables. See the [SW guide](docs/src/schrieffer_wolff.md)
for examples, denominator conditions and supported scope.

For nonlinear oscillators, `occupation_function` supplies ordered functions of
the number operator, and `OccupationSolver` solves SW equations with
occupation-dependent transition gaps. The notebook includes a driven Kerr
oscillator, its harmonic limit, transformed drive, and resonance checks.

Occupation functions and solvers accept tuples of modes, including cross-Kerr
energies and exchange transitions. `frame_transform` adds the time-dependent
unitary connection term, and `schrieffer_wolff(...; time=t)` supports analytic
harmonic generator solving with scalar or occupation-dependent gaps via
`HarmonicSolver`. The notebook includes both separate and combined examples.

`transition_blocks` selects retained occupation/spin transitions and drive
harmonics, allowing resonant exchange to remain while other couplings are
eliminated. `TransitionSolver` handles mixed Pauli/occupation-dependent gaps.
See the [QuantumDevices analysis roadmap](docs/development/quantumdevices_analysis.md)
for the connection to its transmon–resonator and tunable-coupler dev tutorials.

An initial categorical kernel now supports typed objects and morphisms, abstract
algebra presentations, explicit rewrite strategies, and checked finite matrix
representations without creating Hilbert spaces. See [typed maps and abstract
algebras](docs/src/typed_algebras.md) and the [runnable example](examples/typed_maps_and_geometry.ipynb).
Existing quantum-space APIs retain their behavior; the geometric backend migration
is not yet implemented.

See [geometric models](docs/src/geometric_models.md) for finite weighted sections and the spin/oscillator model bridge.

[Composite model guide](docs/src/composite_models.md) · [Migration progress](docs/development/migration_progress.md)

[Finite Fock models and exchange](docs/src/fock_models.md) describes the phase-6 checkpoint.

[Typed calculus and solvers](docs/src/typed_calculus.md) describes the supported phase-7 checkpoint.

Theory records, finite algebraic states, lattice systems, declared smeared fields,
explicit frame transport, locality and polynomial/module adapters are demonstrated
in the [theory extension guide](docs/src/theory_extensions.md).
See the [future capabilities roadmap](docs/development/future_roadmap.md) for
unsupported features and their prerequisites; phase 9 of the migration remains.

Use `rewrite` or `substitute` for a single replacement pass, `simplify` for local
identities and scalar cleanup, and `expand` for ordered polynomial expansion and
collection. These contracts apply to both quantum-space and typed-map expressions.
