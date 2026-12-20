# SymbolicQuantumTheory.jl

The [package guide](docs/README.md) covers the basics through finite
operator matrices. The [example notebooks](examples/README.md)
also cover the newest features under development.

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
for both local composition and independent quantum factors. The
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
\lvert 0\rangle_{\mathrm{z},\mathrm{q1}}\,\lvert 0\rangle_{\mathrm{z},\mathrm{q2}}.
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

## Selecting an algebra formalism

The [integer charge notebook](examples/charge_shift.ipynb) selects
canonical mechanics inside the declaration.

~~~julia
using SymbolicQuantumTheory

@algebra Charge begin
    @formalism CanonicalQuantumMechanics
    @operator N
    @unitary S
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
    @observable H
    @eigenfamily level(E ∈ 1:2, r ∈ 1:2) begin
        @eigen H => E
    end
end

v = Spectrum.level(2, 1)
@assert simplify(Spectrum.H * v) == 2 * v
@assert simplify(v' * Spectrum.level(1, 1)) == 0
simplify(v' * Spectrum.level(2, 2))  # Unknown overlap within one energy level
~~~

`@observable` declares a self-adjoint operator. This is why different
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
    @unitary S
    @basis charge(n ∈ ℤ) begin
        @action S => charge(n + 1)
    end
end

S, charge = Charge.S, Charge.charge
T = operator_matrix(S, charge; labels=-1:1)
@assert T == [0 0 0; 1 0 0; 0 1 0]
@assert (T' * T)[end, end] == 0
@assert operator_matrix(S' * S, charge; labels=-1:1)[end, end] == 1
~~~

The shift takes `charge(1)` to `charge(2)`, outside the chosen labels.
The last column of `T` is therefore zero. In `S' * S` the state returns
to `charge(1)` before the cutoff applies.

Use `rows` and `cols` for different output and input labels. For example,
`operator_matrix(S, charge; rows=0:2, cols=-1:1)` gives the identity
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

@algebra OperatorsABC begin
    @operator A B C
end
(; A, B, C) = OperatorsABC

square = expand((A + B) * (A + B))
@assert square == A*A + A*B + B*A + B*B
@assert collect_coefficients(A*B + B*A + A*B) == 2*A*B + B*A
@assert anticommutator(A, B) == A*B + B*A

@assert factor_left(A*B + A*C) == A * (B + C)
@assert factor_right(B*A + C*A) == (B + C) * A
~~~

`expand` checks the size of the result before distributing. Its
default limit is 4,096 terms. Set `max_terms` to change that limit.
For a restricted operator `R`, distributing `R * (ψ + ϕ)` can introduce
new requirements on `ψ` and `ϕ`. If the domain conditions would change,
the expression stays intact.

To use an equation in one calculation, supply it in `Relations`.
`substitute` replaces one occurrence and returns the scope for the
next step. For a directed rule, call `rewrite_once`. Both match a
contiguous group of terms or factors in written order, even when
independent systems allow equivalent orderings.

~~~julia
scope = extend(Relations(), Equation(A*B, C))
changed, local_scope = substitute(A*B*A, A*B, C, scope)
@assert changed == C*A
@assert first(rewrite_once(A*B*A, RewriteRule(A*B, C))) == C*A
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
    @unitary S
    @commutators begin
        [N, S] => S
    end
end

(; N, S) = ChargeOrder
@assert order_operators(N*S, (S, N)) == S*N + S
@assert order_operators(S*N, (N, S)) == N*S - S

report = order_operators(N*N*S, (S, N); trace=true)
@assert report.expression == S*N*N + 2*S*N + S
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
(; X, Z, z) = SpinBasis

full = resolution(z; trace=true)
@assert full.kind === :identity
@assert operator_matrix(X * full.expression * Z, z) == operator_matrix(X * Z, z)

P = resolution(z; labels=[1])
@assert operator_matrix(P, z) == [0 0; 0 1]
~~~

Use `bound_sum` to write the summand yourself. `expand` evaluates
a finite sum in label order. For dependent indices, each later
domain can use the earlier labels.

~~~julia
held = bound_sum(:n, 0:1) do n
    z(n) * z(n)'
end
@assert expand(held) == full.expression
@assert expand(rename_index(held, :n => :k)) == full.expression

using Symbolics: @variables
@variables n w
weighted = bound_sum(k -> w * z(k), :n, 0:1)
@assert expand(substitute(weighted, Dict(w => n))) == n * z(0) + n * z(1)

@algebra Multiplets begin
    @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
end
jm = Multiplets.jm
states = bound_sum((j, m) -> jm(j, m), (:j, :m), (0:1, j -> -j:j))
@assert expand(states) == jm(0, 0) + jm(1, -1) + jm(1, 0) + jm(1, 1)
~~~

The replacement `n` stays free even though the sum also uses `:n`.
Both `expand` and `resolution` accept `max_terms`, which defaults to 4,096.
For integer charge, `resolution(Charge.charge)` stays formal.
`resolution(Charge.charge; labels=-1:1)` projects onto three states.
The [identity resolution notebook](examples/identity_resolution.ipynb)
shows the difference.

## Traces and density operators

Use `tr(A)` for the trace of a quantum operator. The package extends
`LinearAlgebra.tr`. For the qubit above, the eigenvalues of `Z` give
`tr(Z) == 0`. You can also declare `@trace Z = 0` inside `@algebra`
without defining a basis. The rule applies to the whole operand.
For instance, `tr(Z * Z)` is two, even though `tr(Z)` is zero.

When algebraic rules leave the trace open, the evaluator can sum the
diagonal in a complete finite orthonormal basis. If a finite-dimensional
trace is still unknown, it stays symbolic as a sum over `Spec(A)`,
counting each eigenvalue with its algebraic multiplicity. A single
`@eigenfamily` can describe just part of the spectrum.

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
several systems. Tracing every system gives `tr(ρ)`. See the
[Bell reduction notebook](examples/bell_reduction.ipynb).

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
the map signature.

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
