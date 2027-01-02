# Pullbacks

An ordinary [product](products.md) lets us pair two configurations
recorded at independent times. What if they must describe the same instant?
A **pullback**, also called a **fiber product**, lets us specify which
quantity must agree.

## Reading the notation

The input is a pair of maps with a common target. Read both arrows
toward the center.

$$
X \xrightarrow{\;f\;} Z \xleftarrow{\;g\;} Y
$$

The notation $X\times_Z Y$ shows the three spaces. The equivalent
notation $\operatorname{Pullback}(f,g)$ shows the two arrows.
The constructed space has `.method = pullback` and `.arguments = (f, g)`.

| Diagram label | Where to find it |
| --- | --- |
| $X$ | `f.domain` |
| $Y$ | `g.domain` |
| $Z$ | `f.codomain`, which must equal `g.codomain` |

## The defining square

When the pullback exists, it fills the upper left corner of the square.
Write $P=X\times_Z Y$ for the resulting space. It comes with two projections
$p_1:P\to X$ and $p_2:P\to Y$ that make this square commute.

$$
\begin{CD}
P @>{p_2}>> Y \\
@V{p_1}VV @VV{g}V \\
X @>>{f}> Z
\end{CD}
$$

$$
f\circ p_1=g\circ p_2.
$$

For sets, we can see the constraint directly on points.

$$
X\times_Z Y=\{(x,y)\in X\times Y\mid f(x)=g(y)\}.
$$

Commutativity tells us that every pair in the square satisfies the
constraint. By itself, it would also allow us to discard some valid
pairs. The universal property rules that out.

## The universal property

Take any space $W$ and maps $a:W\to X$ and $b:W\to Y$ satisfying

$$
f\circ a=g\circ b.
$$

There is a **unique** map $h:W\to P$ whose projections recover $a$ and $b$.
We write $h=\langle a,b\rangle_Z$ for this compatible pairing.

$$
\begin{array}{ccccc}
& & W & & \\
& a\,\swarrow & \Big\downarrow{\scriptstyle\,h} & \searrow\,b & \\
X & \xleftarrow{\;p_1\;} & P & \xrightarrow{\;p_2\;} & Y \\
& f\,\searrow & & \swarrow\,g & \\
& & Z & &
\end{array}
$$

$$
p_1\circ h=a,\qquad p_2\circ h=b.
$$

The outer paths express the condition on the inputs. The two upper
triangles specify the map we obtain. As with ordinary products, two
maps into $P$ are equal if both of their projections agree.

## Same spaces, different arrows

Take $X=Y=Z=\mathbb{R}$ and fix $g(y)=y$. Test the pair $(2,4)$
by comparing the two images in the middle of each row.

$$
\begin{array}{ccccc}
2 & \xrightarrow{\;x\mapsto x\;} & 2\ne 4 & \xleftarrow{\;g\;} & 4 \\
2 & \xrightarrow{\;x\mapsto x^2\;} & 4=4 & \xleftarrow{\;g\;} & 4
\end{array}
$$

The first pullback is the diagonal $y=x$. The second is the parabola
$y=x^2$. Only the second contains $(2,4)$, even though both have the
compact label $\mathbb{R}\times_{\mathbb{R}}\mathbb{R}$.

## Example — two configurations at one time

Let $T$ be a time space and let $Q_A,Q_B$ be configuration spaces.
Take $X=T\times Q_A$ and $Y=T\times Q_B$. Choose the time projections
as the defining maps.

$$
\begin{array}{ccc}
X & \xrightarrow{\;f\;} & T \\
(t_A,q_A) & \mapsto & t_A \\
Y & \xrightarrow{\;g\;} & T \\
(t_B,q_B) & \mapsto & t_B
\end{array}
$$

In the ordinary product $X\times Y$, the two times can differ.
The pullback imposes $t_A=t_B$, so a single time coordinate suffices.
The following correspondence gives a canonical isomorphism.

$$
\begin{array}{ccc}
T\times Q_A\times Q_B & \xrightarrow{\;\cong\;} & X\times_T Y \\
(t,q_A,q_B) & \mapsto & ((t,q_A),(t,q_B))
\end{array}
$$

The inverse reads the shared time once and keeps both configurations.
The parentheses on the right show which data each projection recovers.
Removing a repeated time coordinate uses the constraint, so this step
goes beyond the strict associativity of ordinary products.

For trajectories $q_A:T\to Q_A$ and $q_B:T\to Q_B$, define

$$
a=\langle\mathrm{id}_T,q_A\rangle,\qquad
b=\langle\mathrm{id}_T,q_B\rangle.
$$

Both time projections give $\mathrm{id}_T$. The universal property
therefore supplies a unique joint trajectory $\langle a,b\rangle_T$.

## A fiber as a pullback

For a map $f:X\to Z$, the **fiber** over a point $z\in Z$ consists,
in sets, of all $x$ satisfying $f(x)=z$. When the point has a
[representing map](../spaces.md) $\bar z:1\to Z$ from a terminal object,
we can express the fiber $X_z$ by the pullback square

$$
\begin{CD}
X_z @>{i_z}>> X \\
@V{!}VV @VV{f}V \\
1 @>>{\bar z}> Z
\end{CD}
$$

Here $!$ is the unique map to $1$, so $f\circ i_z=\bar z\circ {!}$.
For the time projection $T\times Q_A\to T$, this picks out the
configurations at one fixed time. No bundle structure is needed.

## Symbolic consequences

- Retain the ordered defining maps $f,g$ as the operands of the pullback.
  The names $X,Y,Z$ alone cannot specify which values must agree.
- Distinguish existence of the pullback from compatibility of a particular
  pair of maps into it. Even when $P$ exists, forming $\langle a,b\rangle_Z$
  requires the relation $f\circ a=g\circ b$.
- If compatibility is unresolved, keep the condition visible. An unproved
  equation is still open under the [rules for relations](../relations.md).

## Checking a pairing in Julia

The [pullback notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/pullbacks.ipynb) checks the
diagonal and parabola at $(2,4)$, then works with abstract maps.
For `P = pullback(f, g)` and `joint = pullback_pair(P, a, b)`,
`domain_conditions(joint)` reports any pending compatibility requirement.
The original projection and pairing retain their operands.

Given a local equation $f\circ a=g\circ b$ in `R`, use
`simplify_projection(projection(P, 1) ∘ joint, R)` to recover $a$.
Repeat with index 2 to recover $b$. Without that evidence the
projection remains unevaluated. The indices count the two defining
maps even when one of their domains has several Cartesian factors.

[Back to the overview](../../00_overview.md)
