# Completeness and Hilbert spaces

Let $V$ be a real or complex [inner product space](inner_products.md)
with pairing $b$. The pairing fixes the metric used in the Hilbert space
condition.

$$
d_b(v,w)=\|v-w\|_b=\sqrt{b(v-w,v-w)}.
$$

A sequence $(v_n)$ is **Cauchy** if for every $\varepsilon>0$ there is
an $N$ such that $d_b(v_m,v_n)<\varepsilon$ whenever $m,n\ge N$.
The space is **complete** in $d_b$ if every such sequence converges
to some $v\in V$. A Hilbert space is an inner product space complete
in this metric. Canonical quantum mechanics uses the complex case.

## What the core checks

Use the existing [classification query](../interface.md). The inner
product supplies the mathematical data. Completeness is a property
relative to a metric. The Hilbert space classification adds no operation
and requires no new structure subtype.

1. Select the inner product $b$. If several are available, specify which.
2. Recover $d_b$ from that pairing. No second metric declaration is needed.
3. If $V$ is known to be finite-dimensional over $\mathbb R$ or
   $\mathbb C$, completeness in $d_b$ follows automatically. Otherwise
   check for completeness in $d_b$ directly. Both checks may use
   declarations and [local relations](../relations.md).

| Available information | Result for the selected pairing |
| --- | --- |
| Finite dimension over $\mathbb R$ or $\mathbb C$ | Established in the induced metric |
| Completeness declared for $d_b$ | Established |
| Completeness assumed locally for $d_b$ | Established within that calculation |
| Finite dimensionality unestablished and completeness known only for an unrelated metric | Unresolved |
| Neither finite dimensionality nor completeness established | Unresolved |

A successful query leaves the space and all existing map endpoints
unchanged. Missing evidence does not establish incompleteness.
The core can use a completeness declaration without manipulating
sequences or constructing limits.

For a known complete space, `InnerProductSpace(V, :standard; complete=true)`
records completeness relative to that pairing. This lets the declaration
refer to the pairing data before the metric map exists. For a calculation
that assumes completeness only locally, use
`Assumption(H, Complete(induced_metric(H)))` in a `Relations` collection.
The [inner products notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/inner_products.ipynb)
compares the two queries with and without this assumption.

For example, $\mathbb C^2$ with its standard inner product qualifies
as a qubit Hilbert space without a completeness declaration. The rule
applies only to the induced metric. If finite dimensionality is assumed
locally, the resulting guarantee has the same scope.

## Why completeness matters for bras

Let $V=c_{00}$ be the space of complex sequences with finite support,
with the usual inner product $b(v,w)=\sum_{k\ge1}\overline{v_k}w_k$.
Define

$$
v_n=\sum_{k=1}^{n}2^{-k}e_k.
$$

For $m>n$, the squared distance is
$\sum_{k=n+1}^{m}4^{-k}\le 4^{-n}/3$. Thus $(v_n)$ is Cauchy.
Its limit in $\ell^2$ is $u=(2^{-1},2^{-2},\ldots)$, which has
infinitely many nonzero entries and lies outside $V$.

The same missing vector gives a bounded linear functional on $V$.
Write $j$ for the inclusion. The triangle commutes.

$$
\begin{CD}
c_{00} @>{j}>> \ell^2 \\
@V{L}VV @VV{\langle u,\,\cdot\,\rangle}V \\
\mathbb C @>>{\mathrm{id}_{\mathbb C}}> \mathbb C
\end{CD}
$$

Indeed, $L(w)=\sum_{k\ge1}2^{-k}w_k$ and
$|L(w)|\le\|u\|_2\|w\|_2$. If some $v\in V$ represented $L$, then
evaluating on each $e_k$ would force $\overline{v_k}=2^{-k}$ for every
$k$. No finitely supported vector can do that.

Every vector already determines a bounded functional by pairing.
Completeness lets the later Riesz rule go the other way for **every**
bounded functional. Passing from $c_{00}$ to its completion $\ell^2$
changes the space and requires the explicit inclusion $j$. Declaring
completeness on $c_{00}$ would instead assert a false statement.

[Hilbert space roadmap](../../quantum/hilbert_space_roadmap.md) · [Overview](../../00_overview.md)
