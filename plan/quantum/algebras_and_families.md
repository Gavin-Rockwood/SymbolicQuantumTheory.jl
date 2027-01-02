# Quantum algebras and families of states

## Quantum rules on a fixed system

The same `@algebra` macro accepts [core map rules](../core/algebra/map_algebras.md)
and [quantum expressions](formalisms.md) in separate blocks. Quantum
rules produce a `QAlgebra{F}`, with the same formalism parameter as
`QExpr{F}`. The canonical implementation keeps the quantum expressions
for simplification and exposes the interpreted `Algebra` through `.core`.

### How the macro chooses the algebra

The [charge example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_shift.ipynb) declares operators
and a basis. These three spellings select the same canonical parser.

| Header | Section in the block |
| --- | --- |
| `@algebra Charge{CanonicalQuantumMechanics} begin` | No selector needed |
| `@algebra Charge begin` | `@formalism CanonicalQuantumMechanics` |
| `@algebra Charge begin` | No selector, using the package default |

Use at most one selector. The in-block form is shorthand for the
parameterized header. The optional space follows the name, as in
`@algebra Charge{CanonicalQuantumMechanics} H begin`. The name `Charge`
still binds one reusable instance of `QAlgebra{CanonicalQuantumMechanics}`.
The [package entry point](../../src/SymbolicQuantumTheory.jl) supplies
the default. The [canonical parser](../../src/quantum/formalisms/canonical/algebras/parser.jl)
owns sections such as `@operator`, `@basis` and `@overlaps`.

The [selector](../../src/quantum/interface.jl) resolves a concrete
`QuantumFormalism` type during macro expansion. Use a name bound at
module scope, an alias there, or a qualified name such as
`SymbolicQuantumTheory.CanonicalQuantumMechanics`. Local variables and
function calls cannot select a parser. The selector is removed before
dispatch to `quantum_algebra_macro(::Type{F}, caller, name, [space,] body)`.
The [selection tests](../../test/quantum/canonical/formalism_selection.jl)
show how another formalism can parse its own section.

For a block of rules over existing objects with no selector,
`build_algebra` examines the evaluated left sides. The
[quantum dispatch method](../../src/quantum/algebras/algebras.jl)
selects `QAlgebra{F}` for a `QExpr{F}`, including a quantum operand in a
commutator pair. Ordinary map products and point actions use `Algebra`.

### Algebra boundary

`QAlgebra{F}` follows the same [one-way dependency](formalisms.md#formalism-boundary)
as `QExpr{F}`. All formalisms share the `@algebra` entry point.
Each formalism supplies its own
declaration vocabulary and decides what its rules mean.

| Owner | Responsibility |
| --- | --- |
| Core | Provide the macro entry point, ordinary map and point rules, and an extension point for other declarations. Core can load on its own. |
| Shared quantum layer | Bind `QExpr{F}` to `QAlgebra{F}`. Manage names, captured inputs, reusable instances and ordered rule storage. Delegate validation and compilation to `F`. |
| Canonical mechanics | Interpret operators, families, eigenvalues, adjoints and overlaps. Validate Hilbert spaces and label domains, prepare simplification rules and realize the corresponding core maps. |

The [shared constructor](../../src/quantum/algebras/algebras.jl) checks
member and rule formalisms and calls `compile_quantum_algebra(F, space, rules)`
once per instance. The method returns a named tuple with normalized
`rules`, private `prepared` data and optional public `properties`.
Each rule category holds an ordered tuple. The [canonical compiler](../../src/quantum/formalisms/canonical/algebras/rules.jl)
prepares `PreparedQuantumRule` values and exposes the underlying algebra
as `.core`. Other formalisms choose their own member groups, rule
categories and compiled representation.

Keep the two forms of declaration distinct. Rules over existing
expressions can dispatch on the evaluated operands. A declaration
introducing new names needs a parser before those names have values.
An explicit selector routes the entire declaration to one formalism,
even if two parsers use the same section name. Loading another formalism
must leave an existing declaration's meaning unchanged.

The [isolation tests](../../test/quantum/algebras/shared.jl) load a test
formalism with its own declaration section and compiler without loading
canonical mechanics. The [reuse tests](../../test/quantum/canonical/reusable_algebras.jl)
check independent canonical instances and locally bound names.

### Local rules for existing operators

Take spin $1/2$ in units with $\hbar=1$. Declare the actions at the
two endpoints explicitly. The [spin notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/spin_half.ipynb)
shows the calculation.

```julia
using SymbolicQuantumTheory

H = HilbertSpace(:spin; dimension=2)
J₊ = operator(:J₊, H)
J₋ = J₊'
up = ket(:↑, H; properties=(Normalized(),))
down = ket(:↓, H; properties=(Normalized(),))

@algebra spin begin
    @products begin
        J₊ * J₋ => up * up'
        J₋ * J₊ => down * down'
    end
    @actions begin
        J₊ * down => up
        J₊ * up => 0
        J₋ * up => down
        J₋ * down => 0
    end
end

@assert simplify(J₊ * J₋ * up, spin) == up
@assert evaluate(generate_map(J₊), ket_vector(down), spin.core) == ket_vector(up)
```

The two levels of a ket action are related by evaluation at one.

$$
\begin{CD}
\mathbb C @>{|\downarrow\rangle}>> H\\
@V{\mathrm{id}}VV @VV{J_+}V\\
\mathbb C @>>{|\uparrow\rangle}> H
\end{CD}
\qquad J_+(|\downarrow\rangle(1))=|\uparrow\rangle(1).
$$

The upper boundary $J_+|\uparrow\rangle=0$ has a ket as its result.
An overlap $\langle\uparrow|\downarrow\rangle=0$ has a scalar as its
result. An outer product $|\uparrow\rangle\langle\uparrow|$ is an
operator. The role of the entire path determines which interpretation
is legal, including on a one-dimensional system.

Use `@commutators` to declare a rule such as `[Jz, J₊] => ℏ * J₊`.
The left side denotes `commutator(Jz, J₊)`, the ordered difference
`Jz * J₊ - J₊ * Jz`. The simplifier checks declared commutators
before their constituent products. In a chain ending in a ket, it
tries the rightmost action first. A lowered ket action defines both
the vector rule at $1$ and the corresponding rule between linear
maps from $\mathbb C$. A single rule for one ket does not determine
an operator on the entire Hilbert space.

Use `QAlgebra(H; actions=(J₊ * down => up,))` for the constructor form
restricted to one system. Explicit `RewriteRule` premises apply to both
levels. These declarations are assumptions. The constructors check
roles and spaces and leave consistency between independent assumptions
to the user.

### Choosing a default operator order

For a bosonic mode the commutator gives the correction to an exchange.
The order gives the direction of that exchange. To put creation operators
on the left, list them first.

~~~julia
@algebra Boson begin
    @operator a
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
end

b1 = Boson(:b1)
unit = operator(identitymap(b1.space))
@assert simplify(commutator(b1.a, b1.a')) == unit
@assert simplify(b1.a * b1.a') == b1.a' * b1.a + unit
@assert order_operators(b1.a' * b1.a, (b1.a, b1.a')) == b1.a * b1.a' - unit
~~~

Here `1` means the identity on this particular mode. The bracket is
a formal relation between operators. It needs no choice of basis or
finite cutoff and supplies no evidence that `a` is bounded. The formal
rule stays in the quantum algebra. Explicit map construction still
checks whether the adjoint exists on the full space.

Inspect the order on an instance with `b1.order`. Omit `@order` to leave
products in their written order. A declared bracket can still simplify
as a whole. A requested order alone never licenses a swap of two
operators on the same system. See [ordering and exchange laws](roadmap.md#choosing-an-operator-order)
for the other possible corrections.

## Indexed families

The [two-basis example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb) uses
`ket(0, Qubit; basis=:z)` as another spelling of `Qubit.z(0)`.
See [state families and changes of basis](state_families.md) for
the constructor, identity rules and spectral declarations.
To specify overlaps between two complete finite bases, supply the
target first, as in `@overlaps z y U`. See the
[complex coordinate change](state_families.md#finite-change-of-basis)
for the row and column conventions.

The [angular momentum declaration](#angular-momentum-with-dependent-labels)
uses `@operator` and `@basis` to bind generators and a family of kets.
The two integer examples show how the allowed labels affect adjoints
and transitions. The oscillator has a lowest state. A charge translation
has a predecessor for each label.

### Harmonic oscillator

In the [oscillator notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/harmonic_oscillator.ipynb)
the number label runs over $0,1,2,\ldots$. On the finite span of these
states the annihilation and creation operators are formal adjoints.
Use `@adjoints` to give the creation operator a separate name, or
declare `@action a' => sqrt(n + 1) * fock(n + 1)` directly. With
`@derived N = a' * a` the law `@eigen N => n` applies to the same
ordered product written out as `a' * a`. These declarations specify
actions on the labelled states and leave the maximal domain open.
Generating a full-space adjoint still requires evidence of boundedness.

For $n>0$, lowering gives $a|n\rangle=\sqrt n\,|n-1\rangle$.
At $n=0$, evaluate the weight first and return the zero ket.
No ket with label $-1$ is needed. Raising gives
$a^\dagger|n\rangle=\sqrt{n+1}\,|n+1\rangle$.
Independently applying the two ordered products gives

$$
aa^\dagger|n\rangle=(n+1)|n\rangle,\qquad
a^\dagger a|n\rangle=n|n\rangle.
$$

The difference is $|n\rangle$, including at the vacuum.

### Displacements and coherent states

The [coherent state notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/coherent_states.ipynb) uses
the same Hilbert space for Fock states and coherent states. The declaration
`@operator D(α) :unitary` makes `Boson.D` callable. Each call carries
its scalar arguments, so `Boson.D(α)` and `Boson.D(β)` are distinguishable
and substitutions can change the amplitude. The parameters in a rule
are local to that rule.

Use names or literal numbers in the arguments on the left of a
parameterized rule. A repeated name requires matching values, as
in `E(x, z) * E(z, y) => E(x, y)`. Put computed expressions such
as `α + β` on the right. The current parser accepts family calls in
`@action`, `@adjoints` and `@products`. A parameterized product pattern
consists entirely of family calls. Eigenvalue laws still take the
name of an operator or a derived expression.

For an annihilation operator `a`, use `@eigenfamily coherent(β ∈ ℂ)`
with `@normalized` and `@eigen a => β`. The eigenvalue equation
$a|\beta\rangle=\beta|\beta\rangle$ leaves overlaps between different
coherent states open. In particular, a Kronecker delta would give the
wrong inner product. The displacement acts by

$$
D(\alpha)|\beta\rangle =
e^{(\alpha\bar\beta-\bar\alpha\beta)/2}|\alpha+\beta\rangle.
$$

The same phase appears in the product law. In the algebra block, write

~~~julia
@adjoints D(α) => D(-α)
@products begin
    D(α) * D(β) => exp((α * conj(β) - conj(α) * β) / 2) * D(α + β)
end
@identity D(0) == I
@identity coherent(0) == fock(0)
~~~

The last identity identifies one state across the two families.
It lets the displacement law act on `Boson.fock(0)` and the number
operator law act on `Boson.coherent(0)`. Other Fock and coherent
labels retain their own rules. When simplifying a standalone state,
the right side of the identity gives its preferred spelling.
The identities and parameterized rules live in the local quantum
algebra. `generate_map(Boson.D(α))` realizes one operator with the
declared properties, while `simplify` uses the family rules directly.

### Charge translations

The [charge notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_shift.ipynb) revisits
the shift in the [V1 transmon example](../../V1/examples/transmon_families.jl).
Declare the forward action and the unitarity assumption explicitly.

```julia
@algebra Charge begin
    @operator N
    @operator S :unitary
    @derived jump = (S + S') / 2

    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end

simplify(Charge.N * Charge.charge(2))     # 2|2⟩
simplify(Charge.S' * Charge.charge(2))    # |1⟩

@assert simplify(Charge.charge(3)' * Charge.jump * Charge.charge(2)) == 1//2
simplify(commutator(Charge.N, Charge.S) * Charge.charge(2))    # |3⟩
```

Only `Charge` is bound in the caller. Its members are accessible
directly or by group. For example, `Charge.operators.S` is the same
operator as `Charge.S`. Use `Charge.families.charge` for the callable
family and `Charge.derived.jump` for the derived operator.

Here `@operator S :unitary` supplies the two unitary identities. Translation by
one permutes the integers, so the inverse action lowers the charge by
one. The expression `jump` uses exact rational coefficients.
The number operator $N$ acts formally on finite linear combinations
of the charge vectors. See [the domain of the charge operator](#the-domain-of-the-charge-operator).

For $J=(S+S^\dagger)/2$, the two terms give
$J|2\rangle=(|3\rangle+|1\rangle)/2$. Taking the overlap with
$\langle3|$ gives $(\langle3|3\rangle+\langle3|1\rangle)/2=1/2$.

### Combining operator properties

`@operator N :hermitian` declares self-adjointness in the canonical formalism.
`@operator X :unitary :hermitian` declares both properties.
The order of the properties is immaterial.
With $X^\dagger=X$, the unitary laws reduce to a single
identity $X^2=I$. This reduction needs no basis or matrix realization.
For the integer translation `S` above, keep only `:unitary` since its
adjoint shifts in the opposite direction.

### Reusing the same declaration

An `@algebra` declaration provides a default realization. For example,
`Charge.N` and `Charge.charge(0)` work immediately. Two transmons can
share the declaration and have distinct charge spaces.

```julia
q1 = Charge(:q1)
q2 = Charge(:q2)

@assert q1.space != q2.space
@assert simplify(q1.S * q1.charge(0)) == q1.charge(1)
@assert simplify(q2.S' * q2.charge(1)) == q2.charge(0)
@assert simplify(q1.charge(3)' * q1.jump * q1.charge(2)) == 1//2
```

Passing a compatible Hilbert space directly, as in `Charge(H)`, selects
that space for the operators, family and lowered map rules. Each realization
retains its own algebra for simplification. Repeating the same name with
the same parameters gives the same structural identity. Use distinct
names for different systems.

Scalar coefficients used by a declaration keep their original values.
For instance, `AngularMomentum(:spin; ℏ=1)` uses units with $\hbar=1$
and leaves the original symbolic coefficient intact. Subsequent calls
on that realization inherit its coefficients.

The [symbolic product](formalisms.md#independent-systems) keeps each
transmon's own maps and rules. The [core example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/tensor_actions.ipynb)
checks the same calculation by embedding $S_1$ as $S_1\otimes I_2$.
For the state with charges 2 and 3, the operator $N_1+10N_2$ gives
the coefficient 32. Writing the second transmon first leaves that
coefficient unchanged. Swapping the charges gives 23.

## Three ways to introduce spectral information

| Situation | Declaration | Content |
| --- | --- | --- |
| One known state | `eigenket(:ψ, A, λ)` | $A\lvert\psi\rangle=\lambda\lvert\psi\rangle$ with $\psi\ne0$ |
| An indexed spectrum | `EigenFamily(:level, A, ℕ₀, E)` | $A\lvert n\rangle=E(n)\lvert n\rangle$ |
| Joint eigenstates and transitions | `@eigenfamily` inside `@algebra` | Multiple spectral equations and actions on the same labels |

A family can describe an existing composite Hamiltonian. For example,
given two operators on the same system, the following declaration
assumes a particular energy law for their sum.

~~~julia
using SymbolicQuantumTheory

space = HilbertSpace(:system)
A, B = operator(:A, space), operator(:B, space)
H = A + B
level = EigenFamily(:level, H, 0:2, n -> 2n + 1)
@assert simplify(H * level(1)) == 3 * level(1)
~~~

The constructor declares the law. It does not solve a spectral problem.
A family of common eigenvectors gives no general commutation theorem
outside their span. Labels such as $|E,r\rangle$ can distinguish states
in the same eigenspace without fixing the angle between them. See
[the eigenfamilies example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb).

Inside `@algebra`, use `@eigen` for a scalar coefficient multiplying
the current state and `@action` for the entire output state. The
declaration selects the meaning explicitly, including when an action
takes the state to zero.

## Map interpretation

The label space $L$ indexes a family $k$. The family need not be
linear in its labels. Each resulting ket is linear in its scalar input.

$$
L \xrightarrow{k} \mathrm{Kets}(H)
\xrightarrow{\mathrm{ev}_1} H,
\qquad n\mapsto k(n)\mapsto k(n)(1).
$$

The ket atom stores a structural reference to the declared family and
its ordered labels. A bare tuple on a general ket has no family reference.
A future extension could treat the family itself as a core map into
`Kets(H)`. Explicit realization of `charge(2)` could then evaluate
that map at 2. A named label
space can have concrete membership tests and symbolic membership
requirements. Several labels use a product space with any joint
restrictions. For $|j,m\rangle$, for instance, require $|m|\le j$ and
$j-m\in\mathbb Z$ in addition to the allowed values of $j$.

### The domain of the charge operator

Write $v_n=k(n)(1)=|n\rangle$. The **span** is the smallest vector
subspace containing every $v_n$. It consists of all finite sums

$$
D=\operatorname{span}\{v_n:n\in\mathbb Z\}
 =\left\{\sum_{n\in F} c_n v_n:
 F\subset\mathbb Z\text{ finite},\ c_n\in\mathbb C\right\}.
$$

For instance, $2v_0-i v_3$ belongs to $D$, and $N(2v_0-i v_3)=-3i v_3$.
Each vector can use a different finite set of labels. There is no fixed
cutoff. The span contains zero and vectors of arbitrary norm.

For a complete orthonormal charge basis, the following inclusions
explain why it helps to work on $D$ during algebraic calculations.

$$
D \ \subsetneq\ \mathcal D(N_{\rm max})\ \subsetneq\
\overline D=H,\qquad
\mathcal D(N_{\rm max})=
\left\{\sum_n c_n v_n\in H:\sum_n n^2|c_n|^2<\infty\right\}.
$$

The **closed span** $\overline D$ includes all norm limits of vectors
in $D$. On positive labels, coefficients $1/n^2$ give an infinite
superposition in $\mathcal D(N_{\rm max})$ outside $D$. Coefficients
$1/n$ give a vector in $H$ whose formal image under $N$ has a constant
tail and infinite squared norm. The self-adjoint diagonal charge operator
uses the maximal domain. Its restriction to $D$ suffices for the example.

### What the action determines

The declared actions give $Nv_n=nv_n$
and $Sv_n=v_{n+1}$. The shift square commutes by declaration.

$$
\begin{CD}
\mathbb Z @>{n\mapsto n+1}>> \mathbb Z\\
@V{v}VV @VV{v}V\\
H @>>{S}> H
\end{CD}
\qquad S\circ v=v\circ(\cdot+1).
$$

| Fact | Justification and extent |
| --- | --- |
| $S^\dagger S=SS^\dagger=I_H$ | The declaration makes $S$ unitary on $H$. |
| $S^\dagger v_n=v_{n-1}$ | Apply $S^\dagger$ to $Sv_{n-1}=v_n$. Every integer has a predecessor. |
| $[N,S]v_n=v_{n+1}$ | The two paths give $(n+1)v_{n+1}$ and $nv_{n+1}$. |
| $[N,S]\vert_D=S\vert_D$ | Both maps preserve $D$ and agree on its spanning family. Extending a pointwise calculation requires the general label law and linearity. |
| $\langle m\vert n\rangle=\delta_{mn}$ | Orthonormality was declared. Keep the delta symbolic while label equality is unresolved. |

Representing the span as a restricted operator domain remains a separate
step. The core needs a subspace and an inclusion. Use `dense_domain`
only with evidence of density.

### When can the wrapper derive unitarity?

Separate the construction of a shift from an action declared for an
existing operator. Given an orthonormal family indexed by $\mathbb Z$,
define $S_0$ on $D$ by linearity. A bijection of labels preserves the
norm and has an inverse on $D$.

$$
S_0\sum_{n\in F}c_n v_n=\sum_{n\in F}c_n v_{n+1},\qquad
\left\|S_0\sum_{n\in F}c_n v_n\right\|^2=\sum_{n\in F}|c_n|^2.
$$

Both $S_0$ and its inverse extend continuously to $\overline D$,
so this construction gives a unitary on $\overline D$. A complete
family makes that space $H$. If $S$ already exists on $H$, boundedness
and agreement on a dense $D$ identify it with this extension. The core
allows an everywhere-defined linear map without boundedness evidence.
Keep that distinction when applying the rule.

Even an incomplete family can determine a matrix element. With $S$
bounded and $Sv_n=v_{n+1}$, the adjoint law gives

$$
\langle m|S^\dagger|n\rangle
=\overline{\langle n|S|m\rangle}=\delta_{n,m+1}.
$$

Thus $\langle3|(S+S^\dagger)/2|2\rangle=1/2$. To see why the full
ket $S^\dagger v_2$ can still be unknown, add one orthogonal unit vector
$w$ to the charge space and set $Sw=v_2$. The same forward actions now
give $S^\dagger v_2=v_1+w$. A simplifier can evaluate the matrix
element even when the standalone adjoint action must remain symbolic.

### Finite charge cutoffs

The [V1 transmon notebook](../../V1/examples/transmon_from_scratch.ipynb)
drops hops that leave the interval $[-M,M]$. Let $H_M$ be the retained
space and $P_M$ its orthogonal projection. The compressed shift
$T=P_M S|_{H_M}$ kills $v_M$, while its adjoint kills $v_{-M}$. Hence

$$
T^\dagger T=I_{H_M}-|M\rangle\langle M|,\qquad
TT^\dagger=I_{H_M}-|-M\rangle\langle-M|.
$$

The [charge cutoff notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/charge_cutoff.ipynb) compares
`operator_matrix(S' * S, charge; labels=-M:M)` with `T' * T` for
`T = operator_matrix(S, charge; labels=-M:M)`.
Applying $S$ and then $S^\dagger$ to $v_M$ before
projecting returns $v_M$. Projecting after each factor returns zero.
Keep compression of a whole expression distinct from multiplying the
compressed generators. An exact [matrix representation](../../V1/src/representations/finite/matrix_representation.jl)
must preserve the defining products. The cutoff above fails that test.
Wrapping the top label to the bottom instead preserves unitarity but
changes $[N,T]=T$ at the top label.

## Angular momentum with dependent labels

The [working notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/angular_momentum.ipynb) defines
a single family `jm(j, m)` in one space shared by every allowed $j$.
The ladder formulas apply on the finite linear span of the labeled
states. No cutoff on $j$ is needed. This declaration generalizes the
[V1 angular momentum family](../../V1/src/families/angular_momentum/states.jl).

```julia
using SymbolicQuantumTheory
using Symbolics: @variables
@variables j m ℏ

@algebra AngularMomentum begin
    @operator J² Jz J₊ J₋

    @commutators begin
        [Jz, J₊] => ℏ * J₊
        [Jz, J₋] => -ℏ * J₋
        [J₊, J₋] => 2ℏ * Jz
    end

    @basis jm(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
        @eigen J² => ℏ^2 * j * (j + 1)
        @eigen Jz => ℏ * m
        @action J₊ => ℏ * sqrt((j-m)*(j+m+1)) * jm(j, m+1)
        @action J₋ => ℏ * sqrt((j+m)*(j-m+1)) * jm(j, m-1)
    end
end

let
    (; J₊, Jz, jm) = AngularMomentum
    simplify(J₊ * jm(j, m))
    simplify(J₊ * jm(1, 1))
    simplify(Jz * jm(3//2, 1//2))
end
```

The declaration binds the operators and family to the local algebra.
Each declaration can contain several `@basis` families. An `@eigen`
rule specifies a scalar multiplying the input state. An `@action`
rule specifies the whole result, including any change of labels.
The labels come from the input ket each time a rule matches. The same
action is available on the underlying vector through `AngularMomentum.core`.
The calculation uses formal linear maps. The Hilbert-space domains
of the unbounded operators and their adjoints require separate data.

Here `HalfIntegers(0)` includes $0,1/2,1,3/2,\ldots$. The second
label ranges over $M_j=\{-j,-j+1,\ldots,j\}$. Bind labels from left
to right so the domain of $m$ can use $j$. The family has one input
space, the dependent sum of the $M_j$.

$$
L=\coprod_{j\in\frac12\mathbb N_0}M_j
\xrightarrow{\mathrm{jm}}\mathrm{Kets}(H)
\xrightarrow{\mathrm{ev}_1}H,
\qquad (j,m)\mapsto\mathrm{jm}(j,m)\mapsto|j,m\rangle.
$$

`@basis` declares an orthonormal family whose closed span is the
selected space. Use `@eigenfamily` when completeness is unknown.
This example includes one copy of each allowed spin. Additional copies
require a multiplicity label.

### Several values of $j$ in one calculation

Use a single family and a single raising operator. For instance,

$$
J_+|3/2,-1/2\rangle=2\hbar|3/2,1/2\rangle,
\qquad J_+|1,1\rangle=0.
$$

Each value of $j$ contributes $2j+1$ orthogonal states. This counts
the states at that value of $j$, while the whole family has infinitely
many states. The orbital family restricts $j$ to nonnegative integers.

### Checking the action

Evaluate the weight before constructing the shifted ket. At $m=j$
the raising action returns the zero ket. At $m=-j$ the lowering action
does the same. For unresolved labels the displayed formula uses the
convention that a term with zero weight vanishes. Evaluate the action
at the chosen labels to specialize it to a boundary. The family rejects
provably invalid inputs such as `jm(1, 1//2)` and `jm(j, j+1)`.

For the commutator check, compute the two products from the ladder
actions alone. At $j=1,m=1$ the two paths give

$$
|1,1\rangle \xrightarrow{J_-} \sqrt{2}\hbar|1,0\rangle
\xrightarrow{J_+} 2\hbar^2|1,1\rangle,
\qquad
|1,1\rangle \xrightarrow{J_+} 0 \xrightarrow{J_-} 0.
$$

Their difference agrees with $2\hbar J_z|1,1\rangle$. A general
check must cover the interior and both endpoints, including $j=0$.
Also verify $J^2=J_z^2+(J_+J_-+J_-J_+)/2$ from the action. Report
unresolved conditions separately from contradictions. With unbounded
spin these calculations hold on the common finite span. The abstract
adjoint declarations specify the algebra's involution. Hilbert-space
adjoint identities additionally require compatible operator domains.

## What belongs in a declaration

Use the same composition and point rules as in the core. For example,
an eigenvalue law on a state becomes a rule for evaluating the specified
operator on that vector. A commutator can supply a rule between sums of
parallel maps when the maps have the required linear structure. The
[algebra presentation sketch](../core/algebra/presentations.md)
explores a separate abstract presentation when several representations
need to share the same linear relations.

1. **Algebra.** Name generators and derived expressions. Permit direct
   product, commutator and anticommutator equations independently of
   any state family. For example, an abstract Pauli algebra can declare
   $XY=iZ$ without choosing a basis. In an operator equation, the
   scalar $1$ denotes the appropriate identity map.
2. **Realization.** Bind generators to a space, selected pairing and
   domains. An optional nested family is a convenient way to package
   a realization. Allow other families to be added independently.
   Bind names before resolving references such as `span(charge)`.
   Use immutable declarations and scoped references so the family
   and its operators can refer to each other without cyclic objects.
3. **Evidence.** Keep the declaration that supplied each law. Instantiate
   a label law at matched labels and check roles, fields, endpoints
   and domain requirements before admitting a core equation. Compatible
   endpoints alone cannot distinguish a ket and a bra on $H=\mathbb C$.
   Keep extra assumptions local to the calculation. A named algebra
   should require no global table of rules.
4. **Transformations.** Keep `QExpr{F}` flat and ordered. Match contiguous
   factors, including a composite eigenoperator immediately to the left
   of a ket. Apply enabled actions from the right. Use explicit
   `expand` for distribution and either a declared `@order` or an explicit
   `order_operators` call for reordering products. An equation alone gives
   no preferred rewrite direction.
   Check the complete path before and after a rewrite. A derivation
   should expose the used assumptions and core equations on request.

## Suggested implementation sequence

- **Finite first.** Use two labeled orthonormal kets, $Z|s\rangle=s|s\rangle$
  and $X|s\rangle=|-s\rangle$ for $s\in\{-1,1\}$. Test matrix elements,
  Dirac display, conjugation of bra coefficients, and a second family
  with degenerate eigenvalues and unknown overlaps.
- **Reusable algebras.** Add the constructor and macro paths, direct
  operator equations, derived operators and scoped simplification.
  Check two independent bindings and a composite eigenoperator.
- **Dependent labels.** Use [angular momentum](#angular-momentum-with-dependent-labels)
  to exercise several values of $j$, joint eigenvalues, ladder boundaries and
  independent checks of declared commutators.
- **Integer labels and domains.** Reproduce the charge calculation above.
  Contrast it with the [oscillator](../../V1/examples/custom_algebras.ipynb),
  where $a|0\rangle=0$ must be selected before constructing $|-1\rangle$.
  Keep an unknown boundary case guarded. A unilateral shift on nonnegative
  labels need not be unitary.

[Back to quantum expressions](formalisms.md)
