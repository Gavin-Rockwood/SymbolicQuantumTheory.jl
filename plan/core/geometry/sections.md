# Sections

A [fiber bundle](fiber_bundles.md) assigns a fiber $E_m$ to each
point $m$ of its base. A **section** chooses one point in each fiber
continuously. For a configuration bundle over time, that choice specifies
a trajectory.

## The section law

For a bundle $\pi:E\to M$, a global section is a continuous map
$s:M\to E$ that makes this triangle commute.

$$
\begin{array}{ccc}
& E & \\
s\nearrow & & \searrow\pi \\
M & \xrightarrow{\quad\mathrm{id}_M\quad} & M
\end{array}
$$

$$
\pi\circ s=\mathrm{id}_M.
$$

Thus $s$ is a [right inverse](../maps/maps.md) of the specific projection
$\pi$. Evaluating the law at $m$ gives $\pi(s(m))=m$, which is exactly
the condition $s(m)\in E_m$.

### What the law lets us simplify

Given any $f:X\to M$, associativity and the identity law give

$$
\pi\circ(s\circ f)=(\pi\circ s)\circ f
=\mathrm{id}_M\circ f=f.
$$

In the other order, $s\circ\pi:E\to E$ sends every point of a fiber
to the single point selected by $s$. For example, on a trivial bundle
$T\times Q$ with $s(t)=(t,q(t))$, the two paths act as follows.

$$
\begin{array}{ccccc}
T & \xrightarrow{s} & T\times Q & \xrightarrow{\pi} & T \\
t & \mapsto & (t,q(t)) & \mapsto & t \\
T\times Q & \xrightarrow{\pi} & T & \xrightarrow{s} & T\times Q \\
(t,u) & \mapsto & t & \mapsto & (t,q(t))
\end{array}
$$

The reverse composite need not equal $\mathrm{id}_E$.
The second path changes the input whenever $u\ne q(t)$. It is
[idempotent](../relations.md) because a second pass selects the same point.

## Local sections and gluing

Over an open region $U\subseteq M$, a local section is a continuous map
$s_U:U\to E_U$ with $\pi_U\circ s_U=\mathrm{id}_U$. Composing it with
the inclusion $j_U:E_U\to E$ gives a map into the original total space.

$$
\begin{CD}
U @>{j_U\circ s_U}>> E \\
@V{\mathrm{id}_U}VV @VV{\pi}V \\
U @>>{i_U}> M
\end{CD}
$$

The square says $\pi\circ j_U\circ s_U=i_U$. The inclusion $i_U:U\to M$
keeps the endpoints correct even when $U$ is a proper subset of $M$.

Suppose the regions cover $M$. A family of local sections determines a
unique global section precisely when the selected points agree on every
overlap. For $m\in U\cap V$, the test is

$$
j_U(s_U(m))=j_V(s_V(m)).
$$

In local trivializations write $\Phi_U(s_U(m))=(m,q_U(m))$ and similarly
for $V$. Using the [transition maps](fiber_bundles.md), the same test
in fiber coordinates becomes

$$
q_V(m)=g_{VU}(m)(q_U(m)).
$$

Two coordinate values can differ while representing the same point of $E_m$.

### Example — a section of the Möbius strip

In the [interval description](fiber_bundles.md), the seam identifies $(0,u)$ with
$(1,-u)$. A continuous function $q:[0,1]\to[-1,1]$ defines a section
on the circle exactly when $q(1)=-q(0)$. The choice $q(t)=0$ gives the
centerline. A constant nonzero choice fails at the seam. Thus a bundle
can have a global section even when it has no global trivialization.

## A section as a map and as a point

The function space of sections has construction method `sections` and
arguments `(π,)`. Its projection determines the endpoints of each member.
It participates in the [function space interface](../maps/function_spaces.md).


For a fixed projection, write $\Gamma(E)$ for its set of continuous
global sections. When using $\Gamma(E)$ as a space of fields, any
additional structure on it must be specified separately.

An action may require extra conditions such as differentiability or
fixed endpoints. Let $\mathcal{A}\subseteq\Gamma(E)$ contain the
admissible sections and let $S:\mathcal{A}\to\mathbb{R}$ be an action.

| Expression | Role of $s$ | Result |
| --- | --- | --- |
| $\pi\circ s$ | Map from $M$ to $E$ | Identity map on $M$ |
| $s(m)$ | Map evaluated at a base point | Point of $E_m$ |
| $S(s)$ | Point of $\mathcal{A}$ | Real value of the action |

The [evaluation convention](../maps/composition.md) distinguishes the last
two operations by their domains. If all we know is that $s$ is a section,
its membership in $\mathcal{A}$ may still need to be established.

### Membership checks for an action

| Expression | Required check |
| --- | --- |
| $s(m)$ | $m\in M$ |
| $\pi\circ s$ | The codomain of $s$ equals the domain of $\pi$ |
| $S(s)$ | $s\in\mathcal{A}$, including any boundary conditions |

The same map $s$ occurs in all three expressions. Evaluating the action
requires no wrapper and leaves the endpoints of $s$ unchanged.

[Back to the overview](../../00_overview.md)
