# Boson and fermion modes

What changes when you add a particle at a different site? In a many-body algebra, the occupations of all sites label one state. Each ladder operator acts within that same system. This lets the fermionic ladder actions account for the occupations of earlier sites when they assign a sign. Put fermionic modes that anticommute in the same algebra instance. Operators on distinct systems commute.

For a model with indexed operators and no occupation basis, start with
[local spin commutators](../examples/indexed-spins.md). To apply an
identity only when its indices meet a condition, see
[guarded relations](rewriting.md#Use-a-guarded-relation).

## Choose a site set and an occupation

Give `FermionModes` or `BosonModes` a name and either a site count or a [lattice](../examples/lattice-hopping.md). The sites are numbered from one. Use `f.c(i)` or `f.c[i]` for a fermion annihilator and `b.a(i)` or `b.a[i]` for a boson annihilator. The number operator is `f.N(i)` or `b.N(i)`, with the same bracket syntax available.

Pass `site => occupation` pairs to `fock`. The default occupation is zero, so `f.fock()` is the same state as `f.vacuum`. Fermion occupations are zero or one. Boson occupations are nonnegative integers with no upper cutoff. The `default` keyword sets the occupation of every site omitted from the pairs. Each site may appear at most once among the overrides.

```@example guide-many-body
using SymbolicQuantumTheory
using Symbolics: @variables

f = FermionModes(:fermions, 2)
@assert f.fock() == f.vacuum # hide
filled = f.fock(1 => 1, 2 => 1)

forward = simplify(f.c[1]' * f.c[2]' * f.vacuum)
reverse = simplify(f.c[2]' * f.c[1]' * f.vacuum)
@assert forward == filled && reverse == -filled # hide
@assert simplify(f.c[1]' * f.c[1]' * f.vacuum) == simplify(0 * f.vacuum) # hide
[forward, reverse]
```

The reference creation order is increasing site index in the written operator product, so $|1,1\rangle=\hat c_1^\dagger\hat c_2^\dagger|0\rangle$. In the reverse product, site 1 is occupied when the operator at site 2 acts. Its sign is $-1$ because one earlier site is occupied. Creating twice at the same site gives zero.

## Use formal indices

Omit the site count to work with positive integer sites and symbolic labels. A sparse profile with `default=0` has finite support. With a nonzero background and no finite site count, the profile specifies occupations formally without enumerating all sites.

```@example guide-many-body
formal_fermions = FermionModes(:formal_fermions)
formal_bosons = BosonModes(:formal_bosons)
@variables i j

one_particle = simplify(formal_fermions.c[i]' * formal_fermions.vacuum)
@assert one_particle == formal_fermions.fock(i => 1) # hide
@assert free_indices(one_particle) == Set((i,)) # hide
background = formal_bosons.fock(i => 1, j => 2; default=5)
@assert free_indices(background) == Set((i, j)) # hide
background
```

The background assigns five to unlisted sites and overrides the occupations at $i$ and $j$. If an action depends on whether two indexed sites coincide, it can stay symbolic until the indices are resolved.

The mixed-index relations distinguish bosons and fermions.

$$
[\hat a_i,\hat a_j^\dagger]=\delta_{ij}\hat I,
\qquad
\{\hat c_i,\hat c_j^\dagger\}=\delta_{ij}\hat I.
$$

Two annihilators or two creators give zero under the corresponding commutator or anticommutator. To see the delta as an overlap, create a particle at site $j$ and annihilate it at site $i$. The vacuum matrix element equals one exactly when those sites agree.

```@example guide-many-body
car = simplify(anticommutator(formal_fermions.c[i], formal_fermions.c[j]'))
ccr = simplify(commutator(formal_bosons.a[i], formal_bosons.a[j]'))
overlap = simplify(formal_fermions.vacuum' * formal_fermions.c[i] *
                   formal_fermions.c[j]' * formal_fermions.vacuum)
@assert car == delta(i, j) * formal_fermions.c[i]^0 # hide
@assert ccr == delta(i, j) * formal_bosons.a[i]^0 # hide
@assert overlap == delta(i, j) # hide
car
```

Try using `i` in both slots. The delta becomes one and the anticommutator gives the identity on the whole mode system.

## Bind the site indices

In `sum(A, i)` or `sum(A, (i, j))`, the mode operators in `A` identify the site set. When the indices refer to different systems, supply the domains [explicitly](sums.md).

| Declaration | Range inferred for `i` | What happens on `expand` |
| --- | --- | --- |
| `FermionModes(:f)` | Unspecified site set | The sum stays symbolic. |
| `FermionModes(:f, L)` with symbolic `L` | $1,\ldots,L$ | The sum stays symbolic until you supply a positive integer for `L`. |
| `FermionModes(:f, 2)` | $1,2$ | The two site contributions appear explicitly. |

The same choices work for bosons. In the middle row, `sum(f.N[i], i)` binds `i` and leaves `L` free. Substituting a size in the sum fixes its range. To work with the full two-site occupation basis, construct a two-site instance.

```@example guide-many-body
formal_sum = sum(formal_fermions.c[i]' * formal_fermions.c[j], (i, j))
@assert isempty(free_indices(formal_sum)) # hide
@assert expand(formal_sum) === formal_sum # hide

total_number = expand(sum(f.N[i], i))
@assert simplify(total_number * filled) == 2 * filled # hide
formal_sum
```

An unrestricted pair sum includes $i=j$, so its diagonal terms are number operators. To build a Hamiltonian that hops only between neighboring sites, [sum over lattice bonds](../examples/lattice-hopping.md).

## Choose an exchange angle and occupation cap

Use `multiparticle(θ, L)` for numbered sites with an exchange angle.
On site 2, the annihilator carries a factor $e^{-i\theta n_1}$ from
the occupation on the preceding site. Creation uses the conjugate
phase. At $\theta=\pi/2$, the state with one particle at each site
therefore gives a lowering amplitude of $-i$ on site 2.

```@example guide-many-body
anyons = multiparticle(π/2, 2; name=:anyon_modes)
pair = anyons.fock(1 => 1, 2 => 1)
lowered = simplify(anyons.a[2] * pair)
@assert lowered == -im * anyons.fock(1 => 1) # hide
lowered
```

To put creation on site 2 first, pass the desired order explicitly.
The site order $1 < 2$ gives a factor of $i$ for this exchange.
With symbolic site labels, the exchange stays as written until their
relative order is proven.

```@example guide-many-body
product = anyons.a[1] * anyons.a[2]'
ordered = order_operators(product, (anyons.a[2]', anyons.a[1]))
weighted = im * anyons.a[2]' * anyons.a[1]
@assert ordered == weighted # hide
@assert simplify(product - weighted) == simplify(0 * anyons.a[1]^0) # hide
ordered
```

The local ladder has no upper limit by default. Choose an inclusive
`max_occupation` to cap each site. With cap one, the state above is at
the limit on site 2. The projector `Pmax[2]` retains it and another
creation on site 2 gives zero.

```@example guide-many-body
capped = multiparticle(π/2, 2; max_occupation=1, name=:capped_anyons)
at_limit = capped.fock(1 => 1, 2 => 1)
selected = simplify(capped.Pmax[2] * at_limit)
blocked = simplify(capped.a[2]' * at_limit)
@assert selected == at_limit # hide
@assert blocked == simplify(0 * at_limit) # hide
(; selected, blocked)
```

With cap $K$, the commutator `commutator(a, a')` acts as
$I-(K+1)P_{\max}$ on that site. Below the cap the difference is
$(n+1)-n=1$. At the cap, creation gives zero, so the difference is $-K$.

At angle zero the modes commute across sites. At angle $\pi$ they
anticommute across sites. The unbounded ladder at $\pi$ gives
pseudofermions, and the cap of one gives the usual fermionic ladder.
See [anyon exchange](../examples/anyon-exchange.md) for the phase in
both directions and a comparison against explicit matrices.

## Select particle occupations for a matrix

Use `sector(b, 2)` to select a fixed total, or `sector(b, 0:2)` to select
all occupations up to that total. `length` gives the number of states
and `occupation_labels` lists them in matrix order. A total cutoff selects
matrix endpoints. To change the local ladder itself, set `max_occupation`
on the multiparticle algebra.

For `operator_matrix(A, target, source)`, the target supplies rows and
the source supplies columns. Evaluate a whole product before selection
when its factors visit intermediate totals. `particle_number(ψ)` and
`particle_change(A)` return an integer when the total or change is known
and `nothing` when it is undetermined. See [occupation sectors and
cutoffs](../examples/occupation-sectors.md) for rectangular blocks and
an explicit intermediate vacuum.

## Choose the information your model needs

Imagine putting two particles on three sites. The occupation label tells you how many particles sit at each site. What else do you need to predict the outcome of an experiment?

- **Where can a particle hop?** A set of bonds answers this question. In [hopping on a chain and a ring](../examples/lattice-hopping.md), adding one bond changes the Hamiltonian while the same mode operators and states work for both systems.
- **Which intermediate states matter?** A hop preserves the total particle count, but the first ladder in the calculation changes it. [Occupation sectors and cutoffs](../examples/occupation-sectors.md) shows when to select the rows and columns of a matrix.
- **What happens when two particles exchange places?** In [anyon exchange on a chain](../examples/anyon-exchange.md), the order of the sites determines a phase. The local occupation limit is a separate choice.

Some systems need more information than occupations can supply. Three Fibonacci anyons with the same positions and total charge can have two distinguishable fusion states. The [Fibonacci braid example](../examples/fibonacci-braids.md) uses those two states as a basis and computes the effect of exchanging neighboring pairs.
