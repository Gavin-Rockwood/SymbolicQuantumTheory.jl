# Occupation sectors and cutoffs

A finite matrix can describe a sector of a larger quantum system. `sector(model, n)` selects the states with total occupation `n`. Pass a target sector for the rows of `operator_matrix` and, for a rectangular block, a source sector for its columns. Taking matrix elements of a complete product keeps any paths that leave those states and return.

## Start with one boson on two sites

Use two bosonic modes and the hopping operator $H=a_1^\dagger a_2+a_2^\dagger a_1$. The first term moves a boson from site 2 to site 1. The second term moves it back. Each term preserves the total occupation, so the one-boson sector is closed under $H$.

```@example example-occupation-sectors
using SymbolicQuantumTheory

b = BosonModes(:two_site, 2)
one_particle = sector(b, 1)
@assert occupation_labels(one_particle) == [(1, 0), (0, 1)] # hide

hop = b.a[1]' * b.a[2]
H = hop + hop'
H_sector = operator_matrix(H, one_particle)
@assert particle_change(H) == 0 # hide
@assert particle_number(b.fock(2 => 1)) == 1 # hide
@assert H_sector == [0 1; 1 0] # hide
H_sector
```

The label order is $|1,0\rangle$, then $|0,1\rangle$. Each column gives the output coordinates for one input ket. The first column of $H$ gives the coordinates of $H|1,0\rangle=|0,1\rangle$. Since the sector is closed under $H$, squaring its sector matrix gives the sector matrix of $H^2$.

```@example example-occupation-sectors
twice = operator_matrix(H * H, one_particle)
@assert twice == H_sector^2 == [1 0; 0 1] # hide
twice
```

## Keep the intermediate vacuum

The two factors of $a_1^\dagger a_2$ change the total occupation individually. The path from $|0,1\rangle$ goes through $|0,0\rangle$ before it reaches $|1,0\rangle$. If you take the one-boson matrix of each factor first, both matrices vanish. Their product loses the hopping amplitude.

```@example example-occupation-sectors
whole_hop = operator_matrix(hop, one_particle)
early_projection = operator_matrix(b.a[1]', one_particle) *
                   operator_matrix(b.a[2], one_particle)
@assert whole_hop == [0 1; 0 0] # hide
@assert iszero(early_projection) # hide
(whole_hop=whole_hop, early_projection=early_projection)
```

You can also see the intermediate step with rectangular matrices. Select the vacuum row for $a_2$ and the vacuum column for $a_1^\dagger$. Their product now sums over exactly the intermediate state reached by lowering.

```@example example-occupation-sectors
vacuum_sector = sector(b, 0)
down = operator_matrix(b.a[2], vacuum_sector, one_particle)
up = operator_matrix(b.a[1]', one_particle, vacuum_sector)
@assert down == [0 1] # hide
@assert up == reshape([1, 0], 2, 1) # hide
@assert up * down == whole_hop # hide
(up=up, down=down, hop=up * down)
```

## See the cutoff in a commutator

A range such as `sector(b, 0:2)` retains all states with up to two particles. The two-site cutoff contains six states, ordered by ascending total occupation. Within each total, states with more particles at the first differing site come first. Multiplying the compressed ladders loses the contribution from a further creation at the cutoff, including from $|1,1\rangle$. With a local cap of two, site 1 can still accept a particle from $|1,1\rangle$ to make $|2,1\rangle$.

```@example example-occupation-sectors
cutoff = sector(b, 0:2)
@assert length(cutoff) == 6 # hide
ladder = b.a[1]
exact = operator_matrix(commutator(ladder, ladder'), cutoff)
A = operator_matrix(ladder, cutoff)
Adag = operator_matrix(ladder', cutoff)
compressed = simplify.(A * Adag - Adag * A)
local_cap = multiparticle(0, 2; max_occupation=2, name=:two_site_cap)
capped = operator_matrix(commutator(local_cap.a[1], local_cap.a[1]'), sector(local_cap, 0:2))
@assert [exact[i,i] for i in 1:6] == [1, 1, 1, 1, 1, 1] # hide
@assert [compressed[i,i] for i in 1:6] == [1, 1, 1, -2, -1, 0] # hide
@assert [capped[i,i] for i in 1:6] == [1, 1, 1, -2, 1, 1] # hide
(; labels=occupation_labels(cutoff), exact, compressed, capped)
```
