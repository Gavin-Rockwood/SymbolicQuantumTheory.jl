# Presentations, representations and actions

**Scope.** The [core design](map_algebras.md) starts with maps,
composition rules and evaluations on points. The following sketch is
an optional extension for abstract linear presentations. A bundle
projection, section or transition map can use the core directly.

The existing [`@algebra` interface](../../quantum/algebras_and_families.md)
declares operators and rules. The proposed extension describes the
abstract objects behind those declarations. Its first test is whether
two systems can use the same algebra and simplify the same expression
differently for good mathematical reasons.

## A group, its operators and their linear combinations

**Agreed design, pending core implementation.** The [braid example](../../../docs/examples/braid-words.md)
already runs with ordinary indexed operator rules. To describe what those
operators represent, start with one abstract group presented by generators
and equations. Keep its elements independent of the choice of Hilbert space.

| Mathematical object | Example | What determines its laws |
| --- | --- | --- |
| Group element | $\sigma_i\in B_n$ | The braid presentation and the group axioms |
| Unitary representation | $\rho:B_n\to U(H)$ | The images of generators, subject to unitarity and the defining relations |
| Represented operator | $B_i=\rho(\sigma_i)$ | The chosen action on $H$ |
| Element of the group algebra | $x=2\sigma_1-\sigma_2^{-1}\in\mathbb C[B_n]$ | Linear combinations of group elements with multiplication extended bilinearly |
| Operator in the image algebra | $\rho_*(x)=2B_1-B_2^\dagger$ | The linear extension of the same representation |

The group inverse and the operator adjoint agree under a unitary
representation. The involution on the group algebra also conjugates
the coefficients. A sum of represented operators belongs to the
generated operator algebra and can fail to be unitary. No norm closure
is required for these finite sums.

### One test for the scope of a law

Let $P_i$ exchange coordinates $i$ and $i+1$ on $\mathbb C^n$. Both
$\sigma_i\mapsto P_i$ and $\sigma_i\mapsto \mathrm i P_i$ satisfy
the braid relations. Each side of a braid relation picks up the same
power of $\mathrm i$. Yet the same abstract word $\sigma_i^2$ has
images $I$ and $-I$. A reduction proved in one representation must
stay there. Even the Hilbert space and basis are identical in this test.

### Smallest useful extension

1. Give a presentation a carrier with [group structure](structures.md),
   generators, and defining equations. Keep the direction chosen for
   rewriting separate from those equations.
2. Record an assignment of generator images to maps on a chosen space.
   Check the defining relations independently of the rules being tested.
   Distinguish declarations, proved laws, unresolved cases and counterexamples.
3. Expose the action $(g,v)\mapsto \rho(g)v$ and the linear extension
   on request. The existing [map algebra](map_algebras.md) can continue
   to describe composition and evaluation, including maps between different
   spaces.
4. Let the quantum declaration reference this information and prepare its
   local rules once. Ordinary expression arithmetic should use the existing
   compiled rules. Inspecting the representation or explicitly realizing
   a map can access the formal objects.

### Acceptance checks for the first implementation

| Stage | Build | Independent check |
| --- | --- | --- |
| Presented groups | Support identity, multiplication and inverse on group words. Store defining equations separately from directed reductions. | On three strands verify the braid relation in both orientations. Preserve the square of a generator. The group operations must work without a Hilbert space. |
| Representations and actions | Associate generator images to one presentation and a chosen target. Retain the scope and evidence for each law. | Reuse the same word with both swap assignments above. A third assignment with only the first generator negated is still unitary but violates the adjacent braid relation. Return a witness for the failed equation. |
| Linear extension | Form finite formal linear combinations, extend products bilinearly and the involution conjugate-linearly. | Check that a represented linear combination matches the combination of its images. Compare its action on a ket through both paths. |
| Quantum integration | Prepare indexed rules at declaration time. Preserve the provenance of operators and provide explicit inspection. | Use the same [braid notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/braid_words.ipynb) before and after integration. Ensure simplification and action have zero backend calls. |

Keep the dependency one way. Core owns the objects and laws and must
load without quantum code. The canonical formalism chooses Hilbert
spaces and supplies the notation. Existing `Algebra` objects can carry
rules for general maps, even when those maps have several sources and
targets and no common group presentation.

For oscillator ladders the analogous starting point is a presented
associative algebra with an involution, acting on a common invariant
domain. Finite linear combinations of occupation kets supply such a
domain in the ordinary Fock representation. Treating every ladder as
a bounded operator on the entire Hilbert space would lose this distinction.

## One product, two spins

Consider $w=J_+^2$. For spin $1/2$ both basis states are killed by
two raising steps. For spin $1$ we have

$$
|1,-1\rangle\xrightarrow{J_+}\sqrt{2}\hbar |1,0\rangle
\xrightarrow{J_+}2\hbar^2|1,1\rangle.
$$

For nonzero $\hbar$, this rules out $w=0$ in the abstract algebra.
The spin-$1/2$ identity belongs to that representation. This is
the same distinction tested for a [nonfaithful representation in V1](../../../V1/test/structure/representations.jl).

## What a declaration produces

Keep the convenience of [V1's macro](../../../V1/src/algebra/macro.jl)
and the separation of equations and rewrite choices in
[V1's presentations](../../../V1/src/structure/presentations.jl).
Let a single declaration package two independently usable objects.

1. An algebra presentation gives a scalar field, named generators,
   defining equations and optionally a formal involution. The resulting
   algebra $A$ is available before any Hilbert space is chosen.
2. An optional representation template describes how to bind those
   generators to maps. It can supply several labeled families of states
   and their actions. A user can also provide a different template later.

The macro and ordinary constructors should build the same data. Adding a
state family or choosing a display name leaves the presentation unchanged.

| Declaration | Mathematical role |
| --- | --- |
| `@operator` | Introduces a generator. A domain annotation constrains its realization. |
| `@adjoints` | Specifies the formal star on generators. Extend by conjugate linearity, involution and $(ab)^*=b^*a^*$. |
| `@commutators` | Defines equations such as $J_zJ_+-J_+J_z=\hbar J_+$. |
| `@derived` | Names an existing expression. |
| `@basis`, `@eigenfamily` | Introduces a family in a realization, with explicit label and completeness conditions. |
| `@eigen`, `@action` | Specifies how an element acts on a family member. |

For angular momentum, take $J_z,J_+,J_-$ as generators and consider
defining the Casimir by

$$
J^2=J_z^2+\tfrac12(J_+J_-+J_-J_+).
$$

This definition makes $J^2$ available in every realization. Its value
$\hbar^2j(j+1)I$ is specific to a fixed-spin sector. If $J^2$ is
introduced as an independent generator instead, include the displayed
identity among the defining relations to connect it to the other three.

## The core maps

Start with the free unital associative algebra $F$ of finite linear
combinations of ordered words. Its unit is the empty word. The defining
equations generate a two-sided ideal $I$ from their differences. With
a star, close the ideal under star as well. The presented algebra is
$A=F/I$. These semantics allow a first implementation to carry words
and scoped equations without solving general equality in the quotient.

Assigning maps to generators determines $\widetilde\rho$ on words.
It gives a representation $\rho$ of $A$ when every defining difference
maps to zero and the required star laws hold for a star representation.

$$
\begin{CD}
F @>{q}>> A\\
@V{\widetilde\rho}VV @VV{\rho}V\\
\mathrm{End}(D) @= \mathrm{End}(D)
\end{CD}
\qquad \widetilde\rho=\rho\circ q.
$$

Use $D=H$ for finite spins. For unrestricted angular momentum use the
common invariant finite span $D$ of the basis. Then
$\rho(ab)=\rho(a)\circ\rho(b)$ and $\rho(1)=\mathrm{id}_D$.
For a star representation on a dense invariant domain, check
$\langle\rho(a)u,v\rangle=\langle u,\rho(a^*)v\rangle$ for $u,v\in D$.
Equality of full Hilbert adjoints requires separate domain evidence.

The same information gives a left action
$A\times D\to D$, $(a,v)\mapsto\rho(a)v$. This is the module
structure behind the quantum syntax. An eigenvalue equation constrains
that action on a vector. It does not identify $a$ with a scalar in $A$.
For example, with $v=k(n)(1)$ and $k(n)$ valued in the invariant domain,

$$
(ab,v)\longmapsto\rho(ab)v
=\rho(a)(\rho(b)v).
$$

This justifies acting from the right on a flat product while retaining
the original factor order. A family that spans only a subspace can
determine the action there. Extending it to all of $D$ needs evidence.

## Where the algebra acts

The representation selects the vector space. Write $V$ for that
space, which could be an entire Hilbert space or a common invariant
domain. The two routes from an algebra element and a vector to a
new vector agree by definition.

$$
\begin{CD}
A\times V @>{\rho\times\mathrm{id}_V}>> \mathrm{End}(V)\times V\\
@V{\alpha_\rho}VV @VV{\mathrm{ev}}V\\
V @= V
\end{CD}
\qquad \alpha_\rho(a,v)=\rho(a)(v).
$$

The map $\alpha_\rho$ is bilinear and satisfies
$\alpha_\rho(1,v)=v$ and
$\alpha_\rho(ab,v)=\alpha_\rho(a,\alpha_\rho(b,v))$.
The subscript matters. The same $a$ can give a different answer
even on the same vector space if the generator images change.

A second action follows on linear maps $k:W\to V$. For each $a$,
postcomposition gives a linear map on $\mathrm{Hom}(W,V)$.

$$
W \xrightarrow{k} V \xrightarrow{\rho(a)} V,
\qquad a\cdot k=\rho(a)\circ k.
$$

For $W=\mathbb C$, evaluating the resulting ket at $1$ recovers
the vector action $(a\cdot k)(1)=\alpha_\rho(a,k(1))$. If $V=D$
is a proper domain of an operator on $H$, an arbitrary ket into $H$
needs evidence that its vector lies in $D$ before this formula applies.
An operator $D\to H$ whose outputs can leave $D$ cannot by itself
represent a generator in $\mathrm{End}(D)$.

With $W=V$ this gives left multiplication on endomorphisms. Conjugation
by a unitary and the commutator action of a Lie algebra have different
laws and require separate constructions.

## First implementation boundaries

- Give the algebra a core `Space` with [`AlgebraStructure`](hom.md).
  Abstract generators are points of this space. Their images in
  `End(D)` are maps. Use the selected algebra's multiplication and
  unit. The current endomorphism unit constructs an identity map, and
  the current point product dispatch handles scalar multiplication.
  Both cases need to remain distinct from products of abstract elements.
- Store defining equations on the free expressions. This avoids making
  a space contain equations whose operands already refer to that space.
  Keep structural equality and hashing independent of simplification.
- Treat a candidate assignment separately from a verified representation.
  Check each relation using the supplied images or spanning actions,
  withholding the very equation under test. Distinguish a counterexample,
  an unresolved check and an established law. Record explicit assumptions
  separately. Restrict a verified identity to its proven scope.
- Let [local rewrite rules](../relations.md) choose how to use an
  equation. A commutator can answer a direct query without forcing every
  product into a particular order. A finite cutoff can also be a
  [compression](../../quantum/algebras_and_families.md#finite-charge-cutoffs)
  that fails to preserve products.

The smallest demonstration would build $w$ once, evaluate its images in
both spins, and check that the original expression is unchanged. As a
negative test, reverse the sign of one lowering action and check that
the computed commutator fails on a specific state.
