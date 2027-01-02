# Map algebras

An algebra specifies how maps compose and what they do to points.
Each map supplies its own source and target. The same calculation can
pass through several spaces. The only requirement for a composition is
that adjacent endpoints agree.

$$
X \xrightarrow{f} Y \xrightarrow{g} Z,\qquad
x\mapsto f(x)\mapsto g(f(x)).
$$

| Rule | What it authorizes |
| --- | --- |
| $g\circ f\longrightarrow h$ | Replace this path by the parallel map $h:X\to Z$ in a longer path or an evaluation. |
| $f(x)\longrightarrow y$ | Replace the value at that input by $y\in Y$, including inside $g(f(x))$. |

A point rule alone gives no identity between maps. The user chooses
the algebra for each calculation. An empty algebra leaves the maps and
their ordinary evaluation laws available. The same maps can be used
with a different set of local rules.

## Example with a section

Take the [section law](../geometry/sections.md) on $B$ and choose
a base point $p$ and a total-space point $e$ with $s(p)=e$.

$$
\begin{CD}
B @>{s}>> E\\
@V{\mathrm{id}_B}VV @VV{\pi}V\\
B @= B
\end{CD}
\qquad \pi\circ s=\mathrm{id}_B.
$$

```julia
using SymbolicQuantumTheory

B, E = Space(:Base), Space(:Total)
π, s = Map(:π, E, B), Map(:s, B, E)
p, e = Point(B, :p), Point(E, :e)

@algebra bundle begin
    @products begin
        π ∘ s => identitymap(B)
    end
    @actions begin
        s(p) => e
        π(e) => p
    end
end

r = s ∘ π
@assert simplify(r ∘ r, bundle) == r
@assert evaluate(r, e, bundle) == e
@assert s(p) != e
```

The map $r=s\circ\pi$ selects one point in each fiber. The section
law alone gives $r\circ r=s\circ(\pi\circ s)\circ\pi=r$. The reverse
path $r$ need not be the identity. Giving the point rule $s(p)\to e$
allows evaluation of $r$ on a point whose projection reduces to $p$.
These calculations use maps between plain spaces. Bundle topology
and continuity require their own declarations.

### Reusing a rule block

The [section example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_actions.ipynb) uses
maps with different endpoints. To use the same laws on a second
pair of spaces, call the algebra with replacements for the inputs
used in the declaration.

```julia
B₂, E₂ = Space(:Base2), Space(:Total2)
π₂, s₂ = Map(:π, E₂, B₂), Map(:s, B₂, E₂)
p₂, e₂ = Point(B₂, :p), Point(E₂, :e)
bundle₂ = bundle(; B=B₂, π=π₂, s=s₂, p=p₂, e=e₂)

@assert simplify(π₂ ∘ s₂, bundle₂) == identitymap(B₂)
@assert evaluate(s₂, p₂, bundle₂) == e₂
@assert evaluate(s, p, bundle) == e
```

Omitted inputs keep their values from the declaration. Each call checks
the rebuilt rules against the supplied spaces. A declaration that creates
its own operators can instead [bind them to a target space](../../quantum/algebras_and_families.md#reusing-the-same-declaration).

For another example, a bundle map $\Phi:E\to F$ over $f:B\to C$
has the following compatibility law.

$$
\begin{CD}
E @>{\Phi}>> F\\
@V{\pi_E}VV @VV{\pi_F}V\\
B @>>{f}> C
\end{CD}
\qquad \pi_F\circ\Phi=f\circ\pi_E.
$$

Both paths run from $E$ to $C$. Orienting the law from left to right
lets us find the base point of $\Phi(e)$ from $\pi_E(e)$ even when
the total-space image is unknown.

## Using rules

The constructor `Algebra(; products=(π ∘ s => identitymap(B),), actions=(s(p) => e, π(e) => p))`
builds the same collection as the block. Supply a space as in
`Algebra(V; actions=...)` to restrict the maps to endomorphisms of $V$.
Both forms accept a directed `RewriteRule` with premises. Pass local
`Relations` to `simplify` or `evaluate` to discharge those premises.
For example, `evaluate(s, p, bundle, scope)` uses `scope` only for
that call.

Composition rules are applied before evaluating the remaining factors
from right to left. Use `simplify(π ∘ s, bundle)` for a map and
`evaluate(π ∘ s, p, bundle)` for its value. Rule order matters when
several rules apply. The evaluator detects repeated expressions and
limits the number of rewrites with `max_steps`. These safeguards do
not prove that two different choices of rules yield the same answer.

See the [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_actions.ipynb) for a
concrete evaluation and two spin examples.

## Rules with parameters

Use `ParametricRule(match, build)` when the right side depends on
which map or point matched. The matcher takes a candidate expression.
It returns a tuple of parameters for a match, or `nothing` to skip
that candidate. The builder receives the parameters as separate
arguments. Returning `nothing` leaves the candidate open.

For instance, if a map sends each point $x$ in a family to the
corresponding $y(x)$, the matcher extracts $x$ from the application
and the builder returns $y(x)$. Only the parameters of that particular
application are needed. The instantiated rule still has to preserve
the target space and the domain conditions. The same mechanism supports
[indexed ket actions](../../quantum/algebras_and_families.md#angular-momentum-with-dependent-labels).

## Specializing to linear operators

For endomorphisms on a vector space $V$, the existing
[endomorphism algebra](hom.md) supplies addition, scalar multiplication
and composition. Rules can then express products of operators or
their actions on basis vectors. In the [quantum layer](../../quantum/formalisms.md),
a ket $k:\mathbb C\to H$ supplies a point $k(1)$ of $H$.
The operator $T:H\to H$ gives the ket $T\circ k$ and the vector
$T(k(1))$. A restricted operator keeps its domain conditions.

An abstract [presentation and its representations](presentations.md)
can describe a shared linear algebra across several models.
The section example needs only maps and [local rules](../relations.md).
