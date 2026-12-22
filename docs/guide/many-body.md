# Boson and fermion modes

What changes when you add a particle at a different site? In a many-body algebra, the occupations of all sites label one state. Each ladder operator acts within that same system. This lets the fermionic ladder actions account for the occupations of earlier sites when they assign a sign. Put fermionic modes that anticommute in the same algebra instance. Operators on distinct systems commute.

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

In `sum(A, i)` or `sum(A, (i, j))`, the mode operators in `A` identify the site set. A finite instance supplies its one-based range. With an unspecified site set, the sum binds the indices and stays held under `expand`. When the indices refer to different systems, supply the domains [explicitly](sums.md).

```@example guide-many-body
formal_sum = sum(formal_fermions.c[i]' * formal_fermions.c[j], (i, j))
@assert isempty(free_indices(formal_sum)) # hide
@assert expand(formal_sum) === formal_sum # hide

total_number = expand(sum(f.N[i], i))
@assert simplify(total_number * filled) == 2 * filled # hide
formal_sum
```

An unrestricted pair sum includes $i=j$, so its diagonal terms are number operators. To build a Hamiltonian that hops only between neighboring sites, [sum over lattice bonds](../examples/lattice-hopping.md).
