# State families and changes of basis

[Two bases of one qubit](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/multiple_bases.ipynb) introduces
named basis kets. [Eigenfamilies and degeneracy](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/eigenfamilies.ipynb)
shows how to declare states without assuming a complete basis.
[Changing basis](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/basis_change.ipynb) uses a complex
overlap table for [finite coordinate conversion](#finite-change-of-basis).

## Decision — general kets and basis kets

A general ket belongs to a Hilbert space. A basis constructor belongs
to the algebra instance. Here `H = Qubit` and `H.space` is the underlying
Hilbert space. Use `H.z(0)` directly or select the same constructor by name.

| Input | Meaning |
| --- | --- |
| `ket(:ψ, H.space)` | A general ket, with no implicit basis, normalization or eigenvalue |
| `ket((0,), H.space)` | A general indexed ket, distinct from every named basis ket |
| `ket(0, H; basis=:z)` | `H.z(0)` |
| `ket((0,), H; basis=:z)` | `H.z(0)` |
| `ket((j,m), J; basis=:jm)` | `J.jm(j,m)` for the angular momentum instance `J` |

A general ket can carry independent properties and appear in an
explicit equation such as `A * ψ => λ * ψ`. The existing
[vector and number methods](../../src/quantum/formalisms/canonical/spaces.jl)
retain their meaning. For instance `ket(0, ComplexField())` is the zero
vector. A `basis_vector(H.space, i)` belongs to the coordinate vector
construction. Relate it to a named family only by explicit identification.

**Thin wrapper.** The algebra overload checks that the selected member
is a declared basis. An arbitrary function in `QAlgebra.families`
doesn't qualify. It then calls the constructor directly.

~~~julia
labels = data isa Tuple ? data : (data,)
getproperty(H, basis)(labels...)
~~~

The constructor checks the number and ranges of the labels, selects
the pairing and binds the ket to the algebra. A single symbol, number
or symbolic scalar is one label. The algebra overload requires the
`basis` keyword. Unknown names, operators, derived members and ordinary
functions are invalid selectors. A bare Hilbert space has no basis
registry, so `ket(0, H.space; basis=:z)` directs you to use `H`.

## The first calculation

~~~julia
space = HilbertSpace(:qubit; dimension=2)
@algebra Qubit space begin
    @operator X Z
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
        @action X => z(1 - n)
    end
    @basis x(n ∈ 0:1) begin
        @eigen X => 1 - 2n
        @action Z => x(1 - n)
    end
end

H = Qubit
@assert H.z(0) == ket((0,), H; basis=:z) == ket(0, H; basis=:z)
@assert ket(0, H; basis=:z).algebra === H
@assert H.z(0) != H.x(0)
@assert simplify(H.Z * H.z(0)) == H.z(0)
@assert simplify(H.Z * H.x(0)) == H.x(1)
@assert simplify(H.x(0)' * H.x(1)) == 0
ψ = ket(:ψ, H.space)
@assert simplify(H.Z * ψ) == H.Z * ψ
v = ket((0,), H.space)
@assert simplify(H.Z * v) == H.Z * v

q1, q2 = Qubit(:q1), Qubit(:q2)
@assert ket(0, q1; basis=:z) == q1.z(0) != q2.z(0)
~~~

Both bases describe one physical system. The cross overlap
`H.z(0)' * H.x(0)` stays unresolved until a relation fixes it.
Even the declared Pauli actions leave a relative phase between the
two families. For two independent instances, `q1.z(0) * q2.x(0)` has
two output systems. `q1.z(0) * q1.x(0)` is an invalid product of kets.

## Which facts come with a family?

Choose the weakest declaration that describes the available information.
All three support `@action` for a transition and `@eigen` for a scalar
eigenvalue law. An eigenvalue law on a general ket states an equation
that also holds for the zero vector.

| Declaration | What it supplies | What still needs evidence |
| --- | --- | --- |
| `@family` | Ordered, possibly dependent labels and a ket for each admissible tuple | Nonzero vectors, norms, overlaps, span and spectral laws |
| `@eigenfamily` | Nonzero kets and at least one eigenvalue law | Unit norms, orthogonality, completeness and the rest of the spectrum |
| `@basis` | Orthonormality and closed span equal to the chosen Hilbert space | Operator actions, cross overlaps and convergence for an infinite calculation |

Inside `@family` or `@eigenfamily`, use `@normalized` for unit norms
or `@orthonormal` for an orthonormal subset. Only `@basis` is eligible
for the `basis` keyword. A two-dimensional space can contain a family
with three labels and an orthonormal subset with one label. A complete
orthonormal basis of that space must have two labels.

For a self-adjoint Hamiltonian and eigenstates $u$ and $v$ the two
ways to evaluate the matrix element give

$$
\langle H u,v\rangle=\langle u,H v\rangle,\qquad
(E_u-E_v)\langle u,v\rangle=0.
$$

Different energies imply orthogonality when the difference is known
to be nonzero. Degenerate energies leave the overlap open. So do
symbolic labels whose eigenvalues could agree. An ordinary `@operator`
alone supplies no self-adjointness evidence. The [worked example](../../README.md#state-families-and-degeneracy)
uses `@hermitian`.

An admissible label can depend on earlier labels. In `jm(j,m)` both
labels can stay free. The constructor checks concrete inputs and
treats symbolic labels as variables in the declared ranges. A zero
ladder weight vanishes before the shifted label is constructed.
This convention gives `jm(j,m)' * jm(j,m)` the value one for a basis.
The same conclusion needs normalization evidence for an eigenfamily.

The [scoped matcher](../../src/core/algebra/algebras.jl) passes the
current `Relations` to the underlying inner-product rule. It therefore
uses the same local evidence as `simplify`. A self-adjointness assumption
made for one calculation leaves the original algebra unchanged.

## Standalone declarations

Use [the ordinary Julia constructors](../../src/quantum/formalisms/canonical/states/state_families.jl)
for a single label domain or a single eigenket. For a family with
dependent labels or several simultaneous eigenvalue laws, use a block
inside `@algebra`.

~~~julia
using SymbolicQuantumTheory

space = HilbertSpace(:system)
A = operator(:A, space)
trial = StateFamily(:trial, space, 0:2; normalized=true)
level = EigenFamily(:level, A, 0:2, n -> n + 1)
ψ = eigenket(:ψ, A, 2)
@assert squared_norm(trial(0)) == 1
@assert simplify(A * level(2)) == 3 * level(2)
@assert simplify(A * ψ) == 2 * ψ
~~~

`eigenket(:ψ, A, 2)` declares a nonzero state. The overload
`eigenket(v, A, 2)` for an existing ket checks nonzero evidence first.
Zero is a valid eigenvalue. The zero vector cannot be an eigenket.
Standalone eigenvalue declarations currently require an operator
defined on the full Hilbert space with no pending domain conditions.

For an operator already bound to an algebra, use the returned instance
to access both the operator and its new family.

~~~julia
@algebra Model begin
    @operator T V
    @derived H = T + V
end

energies = EigenFamily(:level, Model.H, 0:2, n -> n + 1)
system = with_family(Model, energies)
@assert simplify(system.H * system.level(2)) == 3 * system.level(2)
@assert !hasproperty(Model, :level)
~~~

The returned instance can be rebuilt as `system(:second)` because
`H` is a named member of `Model`. Give an external composite a
`@derived` name if you want the algebra to retarget it on a new space.
For a single eigenket attached to a bound operator, retrieve the
corresponding operator from the ket's algebra, as in
`ψ = eigenket(:ψ, Model.H, 2)` and `simplify(ψ.algebra.H * ψ)`.

## Identity and compatibility

[The family constructor](../../src/quantum/formalisms/canonical/states/families.jl) stores a
[`BasisKetLabel`](../../src/quantum/formalisms/canonical/states/labels.jl) in the underlying ket map. It contains an immutable
family reference and the ordered indices. The reference identifies
the namespace, declaration, family name, family kind and label domains.
Dependent domains refer to earlier labels by position. Changing a
coefficient in an operator action preserves the state identity.
Changing the allowed range changes the identity. The map already
carries the space, pairing, signature and properties.

Tuples, ranges, integer lattices and `HalfIntegers` have structural
domain keys. An opaque custom domain needs a stable key before it can
be used in a basis. When the space has a known dimension and the
independent domains have known finite sizes, the declaration checks
each basis against that dimension separately.

The algebra instance holds the constructors. The matcher checks both
the family and the operator before applying an action, and only applies
orthonormality within one family. Each basis describes the same system.
For example `q1.x(0)` and `q1.z(0)` both have output space `q1.space`.
In notebook output the subscript on $|0\rangle_{\mathrm{q1}}^{(\mathrm{z})}$
identifies the named system. The parenthesized superscript identifies
the basis. Omit it when the basis is unambiguous. Keep the system
label even when a [partial trace](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bell_reduction.ipynb)
leaves only one system.

**Migration.** Existing calls to `charge(0)` and `jm(j,m)` keep their
meaning. Replace any bare tuple intended as a basis member with the
named constructor or `ket((j,m), J; basis=:jm)`. The
[regression tests](../../test/quantum/canonical/state_families.jl) check
that the three forms of `z(0)` share one dictionary key while `x(0)`
and a general tuple each have a key of their own. The distinction
survives map generation and evaluation at one.

`with_family` returns a new instance with its own bound members.
Conflicting names and mixed bindings on one system are rejected.

## First implementation sequence

Steps 1 through 5 are complete.

| Step | Change | Verification before moving on |
| --- | --- | --- |
| 1. Identity | Add the forwarding overload, named payload and one shared way to unpack a family and its labels in [ket construction](../../src/quantum/formalisms/canonical/spaces.jl), matching, display and diagrams. | Start with just `z`. The three `z(0)` forms give one dictionary key and a general tuple gives a second. Repeat after map generation and evaluation at one. A general ket has no automatic overlap or shift. Test invalid names and ranges. |
| 2. Two bases | Let [the macro](../../src/quantum/formalisms/canonical/algebras/parser.jl) accept both blocks. Match by operator **and** family. Separate action registration from the orthonormal overlap rule in [algebra lowering](../../src/quantum/formalisms/canonical/algebras/actions.jl). | Add `x(0)` as a third key. Run the first calculation with the blocks in both orders. Test `simplify`, explicit algebra selection, bra actions, `.core` map and vector rules, a joint state and a scoped unknown overlap. |
| 3. Weaker declarations | Extend [macro selection](../../src/core/algebra/algebras.jl) and the quantum parser for general and spectral families. Add standalone declarations for composite operators. Reuse the [prepared rule path](algebra_simplification.md). | A degenerate pair with unknown Gram matrix stays unresolved. Reject a zero eigenket. Check normalization and domain conditions independently. Exercise free `j,m`, symbolic labels, changed gains and conflicting scopes. |
| 4. Relate two families | Supply one direction of an overlap law. Infer the reverse by conjugation and expose finite basis conversion on request. | Keep an undeclared cross overlap symbolic. Establish it locally, check the conjugate, then leave that scope and recover the unknown. Verify a complex phase and a round trip. |
| 5. Coordinates | Build finite matrix elements from ordinary products and provide explicit row and column bases. Reuse the resulting data for finite representations and projections. | Compare Pauli matrices and a two-system ordering permutation. Check a charge cutoff that breaks a product law. |

The direct scalar path and checked path must agree. Include the family
reference in action and overlap matching and in any cache that spans more
than one family. A transition may target a different family. Send general
linear combinations and missing evidence through ordinary checked rules.
Retain the rewrite budget and the caller's assumptions.

## Finite change of basis

For ordered orthonormal bases `a` and `b` of the same Hilbert space, use
rows in the target basis and columns in the source basis.

$$
U_{ij}=\langle a_i \mid b_j\rangle,\qquad
[v]_a=U[v]_b,\qquad [A]_a=U[A]_bU^\dagger .
$$

The inner product is linear in its second argument. Thus the first
column of `basis_change(Q.z, Q.y)` lists the `z` coordinates of
`Q.y(0)` when the labels are ordered `0, 1`. For the conventional
phase choice this gives

$$
U_{z\leftarrow y}=\frac{1}{\sqrt{2}}
\begin{pmatrix}1&1\\ \mathrm{i}&-\mathrm{i}\end{pmatrix}.
$$

The lower-left entry is $\mathrm{i}/\sqrt{2}$. Reversing the bra and
ket gives $-\mathrm{i}/\sqrt{2}$ in the upper-right position. Declare
one direction. The reverse follows by conjugation.

~~~julia
using SymbolicQuantumTheory

@algebra Q begin
    @hermitian Z
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
    end
    @basis y(n ∈ 0:1) begin
        @action Z => y(1 - n)
    end
    @overlaps z y sqrt(1 // 2) * [1 1; im -im]
end

U = basis_change(Q.z, Q.y)
v = change_basis([1, 0], Q.z, Q.y)
change_basis(v, Q.y, Q.z)
~~~

| Call | Result |
| --- | --- |
| `with_overlaps(Qubit, :z, :y, U)` | A new algebra with the table installed. Use its members together. |
| `overlap_matrix(Q.z, Q.y)` | Pairwise overlaps, with undecided entries left symbolic |
| `basis_change(Q.z, Q.y)` | A verified matrix mapping `y` coordinates to `z` coordinates |
| `change_basis(v, Q.z, Q.y)` | The coordinates `U * v` in `z` |

An exact change of basis requires $U^\dagger U=I$ and $U U^\dagger=I$.
For operators with known action matrices in both bases the additional
test is $A_a U=U A_b$. For example, the identity table passes both
unitarity tests but contradicts `Z` acting diagonally on `z` and
flipping the two `x` states. A floating-point approximation supplies
no exact rewrite evidence.

Finite ranges and tuples use declaration order by default. For several
independent labels the last index changes fastest. Explicit `rows` and
`cols` set the order of target and source labels. For a full coordinate
conversion they must enumerate both bases once. For dependent labels,
supply an explicit order and a known dimension so completeness can be
checked. A multi-index label is one tuple, such as `(j,m)`.

`with_overlaps` accepts a matrix or a function of the two labels. A
function receives the target label first. The algebra stores the
entries at declaration time. Editing the supplied matrix later leaves
the algebra unchanged. Use an explicit subset of rows or columns to
declare individual entries. A partial table alone cannot justify a
full coordinate conversion. Simplification uses known overlaps without
rewriting a ket into another basis.

The [overlap matcher](../../src/quantum/formalisms/canonical/states/overlap_rules.jl)
looks up these entries in either direction. [Overlap registration](../../src/quantum/formalisms/canonical/states/overlaps.jl)
validates a full declaration once. The [coordinate routines](../../src/quantum/formalisms/canonical/representations/basis_change.jl)
reuse its entries under reordering.
Each pair of bases accepts one declaration. To replace a partial table
with a full one, attach the full table to the original algebra.

## Operator matrices and projections

`operator_matrix(A, target, source=target)` evaluates
`simplify(out' * A * input)` for each target row and source column.
The result is an ordinary Julia matrix. Unknown entries stay symbolic.
Use `relations` to supply local facts.

| Selection | Meaning |
| --- | --- |
| `operator_matrix(Q.Z, Q.z)` | Enumerate the complete finite basis in declaration order. |
| `operator_matrix(Q.Z, Q.z, Q.x)` | Use `z` rows and `x` columns. |
| `labels=-2:2` | Use the same five labels on both sides. |
| `labels=(-1:1, 0:1)` | Take all six combinations, with the first index varying slowest. |
| `labels=[(0,0), (1,-1), (1,0)]` | Select exactly these three states, in this order. |
| `rows=0:2, cols=-1:1` | Select output and input labels independently. |

Each side needs either a complete, finitely enumerable basis or an
explicit finite selection from a declared orthonormal family. State
constructors check each selected label. For dependent indices such as
`jm(j, m)`, use specific pairs when a Cartesian product would include
invalid states. For [independent systems](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/operator_matrices.ipynb)
the tuple of families gives the system order at export time. Reversing
the order permutes coordinates and leaves the symbolic operator unchanged.

Selecting only some labels restricts the input and projects the output.
The [charge shift cutoff](algebras_and_families.md#finite-charge-cutoffs)
illustrates why evaluating a whole product before this projection can
differ from multiplying two truncated matrices. A finite table alone
establishes neither invariance of the selected span nor boundedness of
the original operator.
