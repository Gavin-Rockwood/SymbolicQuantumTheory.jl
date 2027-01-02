# Dual spaces, Riesz representation and adjoints

## Which functionals are bras?

Let $H$ be a complex [Hilbert space](hilbert_spaces.md). Two function
spaces have the same endpoints but different membership requirements.

| Space | Members |
| --- | --- |
| Algebraic dual $H^\#$ | All complex-linear maps $H\to\mathbb C$ |
| Continuous dual $H^*$ | [Bounded](bounded_maps.md) complex-linear maps $H\to\mathbb C$ |

They coincide in finite dimensions. The canonical layer uses $H^*$
as the underlying space of bras. These duals can reuse the existing
linear and bounded linear map spaces.

## From a vector to a functional

Fix an [inner product](inner_products.md) linear in the second argument.
The Riesz map takes a vector to a map.

$$
\begin{array}{ccc}
H & \xrightarrow{\quad R_H\quad} & H^* \\
v & \mapsto & \ell_v \\
& & \ell_v(x)=\langle v,x\rangle_H
\end{array}
$$

The two levels have different scalar rules.

$$
R_H(av)=\overline a\,R_H(v),\qquad
\ell_v(ax)=a\,\ell_v(x).
$$

Thus the [signature](../maps/maps.md) of $R_H$ has one conjugate-linear
slot. Each output $\ell_v$ has one linear slot. Evaluating $R_H(v)$
returns a map because the codomain is a function space.

The Riesz representation theorem says that every $\ell\in H^*$ is
$\ell_v$ for exactly one $v\in H$, and $\|\ell_v\|=\|v\|$. This
authorizes both inverse laws. A bare inner product already gives the
forward map. Recovering a vector from an arbitrary continuous functional
uses [completeness](hilbert_spaces.md).

## The dual map acts on functionals

Let $A:H\to K$ be bounded and linear. A functional $\ell\in K^*$
can act on the output of $A$.

$$
\begin{array}{ccccc}
H & \xrightarrow{A} & K & \xrightarrow{\ell} & \mathbb C \\
x & \mapsto & A(x) & \mapsto & \ell(A(x))
\end{array}
$$

Fix $A$ and vary $\ell$. The operation taking $\ell$ to the composite
is called **precomposition**. It gives the continuous dual map

$$
A':K^*\to H^*,\qquad A'(\ell)=\ell\circ A.
$$

The direction reverses because the new functional takes inputs from
$H$. Evaluating it gives $[A'(\ell)](x)=\ell(A(x))$. In Dirac notation,

$$
\langle\psi|\ \longmapsto\ \langle\psi|A.
$$

This step needs no inner product or conjugation. Boundedness ensures
the composite is continuous. The same construction on algebraic duals
works for every linear map.

## From a map to its adjoint

The adjoint is the unique map making the square commute.

$$
\begin{CD}
K @>{A^\dagger}>> H \\
@V{R_K}VV @VV{R_H}V \\
K^* @>>{A'}> H^*
\end{CD}
$$

$$
A^\dagger=R_H^{-1}\circ A'\circ R_K,\qquad
\langle A^\dagger y,x\rangle_H=\langle y,Ax\rangle_K.
$$

The two conjugate-linear maps in the composite make $A^\dagger$ linear
in $y$. Taking the adjoint is itself conjugate-linear in $A$.
For a scalar map $A(z)=iz$, precomposition sends $\ell$ to $i\ell$,
whereas $A^\dagger(z)=-iz$. This distinguishes the two constructions.

**Decision.** For bounded linear $A:H\to K$, construct $A^\dagger$ as
a bounded linear [core map](../maps/maps.md) from $K$ to $H$ with
`.method = adjoint` and `.arguments = (A,)` when both pairings are
unambiguous. If a choice is needed, record the selected source and
target pairings of $A$ in the operands. Different pairing choices
distinguish the resulting expressions.

Use the square as the defining law. Expand through Riesz only on
request, using the same pairings. For example, constructing
`adjoint(B ∘ A)` keeps the composite as its single operand when
pairings are unambiguous. Reversing the factors is a separate rewrite.

The [bounded maps and adjoints notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/bounded_maps_and_adjoints.ipynb)
uses `expand_adjoint` to display the three maps in the Riesz construction.
Use `simplify_operator` to apply the product rule when the required
boundedness and pairing choices are available.

## First rewrite rules

For bounded $A,C:H\to K$, $B:K\to L$ and $a\in\mathbb C$:

$$
\begin{aligned}
(BA)^\dagger &= A^\dagger B^\dagger,\\
(aA+C)^\dagger &= \overline a\,A^\dagger+C^\dagger,\\
(A^\dagger)^\dagger &= A,\\
(\mathrm{id}_H)^\dagger &= \mathrm{id}_H.
\end{aligned}
$$

Use matching pairings throughout. In the product rule the two adjoints
must use the same pairing on $K$. For the double adjoint, reverse the
original source and target pairing choices on the second application.
These hypotheses suffice for the entire table. They impose no global
boundedness requirement on operator algebra.

## The ket check

Let $\psi_v:\mathbb C\to H$ send $z$ to $zv$. For every $x\in H$,

$$
\psi_v^\dagger(x)
=\langle 1,\psi_v^\dagger x\rangle_{\mathbb C}
=\langle\psi_v(1),x\rangle_H
=R_H(v)(x).
$$

Thus taking the adjoint of a ket and applying Riesz to its vector give
the same functional. In [canonical QM](../../quantum/formalisms.md),
the result belongs to the distinguished bra space. The reverse operation
recovers the ket. A first check is $(i\psi_v)^\dagger=-i\psi_v^\dagger$.

## When the operator has a restricted domain

Let $A:D(A)\to K$ be linear with $D(A)$ dense in $H$. For $y\in K$,
the adjoint is defined at $y$ precisely when there is a finite $M_y$
such that

$$
|\langle y,Ax\rangle_K|\le M_y\|x\|_H
\quad\text{for all }x\in D(A).
$$

This functional then extends uniquely to $H$ by density. Riesz gives
its representing vector $A^\dagger y$. Only this functional needs a
bound for the chosen $y$. The operator $A$ itself may be unbounded.

Keep $A^\dagger:D(A^\dagger)\to H$ and its domain explicit. When
membership is unresolved, retain the [domain condition](../domains.md).
Do not apply the full-space product or double-adjoint rules automatically.
In particular, self-adjointness requires equality of the domains as
well as equality of the actions.

The [restricted adjoint example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/restricted_adjoints.ipynb)
declares the original dense domain with `dense_domain`. It then checks
membership in `domain(adjoint(A))` before and after supplying local
evidence for a particular vector.

[Hilbert space roadmap](../../quantum/hilbert_space_roadmap.md) · [Overview](../../00_overview.md)
