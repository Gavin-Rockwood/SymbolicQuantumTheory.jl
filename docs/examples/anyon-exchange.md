# Exchange two ordered anyon modes

Does it matter whether you remove a particle from site 1 before or after
you create one at site 2? For bosons the two orders give the same state.
For anyons on an ordered chain the amplitudes can differ by a phase.
For distinct sites we use the convention of
[Arcila-Forero, Franco, and Silva-Valencia, Eq. (2)](https://arxiv.org/pdf/1604.02466#page=3).

$$
a_i a_j^\dagger = e^{i\theta\,\operatorname{sgn}(j-i)} a_j^\dagger a_i.
$$

The phase is $e^{i\theta}$ for $(i,j)=(1,2)$ and $e^{-i\theta}$ for $(2,1)$.
We can build this example with two ordinary boson modes and a diagonal
matrix. The site order alone is enough to specify the sign.

## Attach an occupation phase

Start with two bosonic modes. Set $a_1=b_1$ and $a_2=e^{-i\theta N_1}b_2$, where $N_1$ counts bosons on site 1. Removing a particle at site 2 multiplies the amplitude by $e^{-i\theta n_1}$. The corresponding creation operator uses the conjugate phase.

The matrices below keep occupations zero through two on each site. We use inputs with at most one particle per site, so each intermediate occupation in the exchange calculation fits inside the selected basis.

```@example anyon-exchange
using SymbolicQuantumTheory
using LinearAlgebra: Diagonal, diag

bosons = BosonModes(:anyon_sites, 2)
labels = [(n1, n2) for n1 in 0:2 for n2 in 0:2]
matrix(op) = ComplexF64.(numerical.(operator_matrix(op, bosons.fock; labels)))
b1, b2 = matrix(bosons.a(1)), matrix(bosons.a(2))
occupation1 = real.(diag(matrix(bosons.N(1))))

a1 = b1
a2(angle_over_pi) = Diagonal(cispi.(-angle_over_pi .* occupation1)) * b2
second = a2(1//2)
low = findall(label -> all(n -> n <= 1, label), labels)
nothing # hide
```

The argument `angle_over_pi` is $\theta/\pi$. Julia's `cispi(x)` computes $e^{i\pi x}$, so `a2(1//2)` uses $\theta=\pi/2$. The indices in `low` select input columns whose occupations are at most one on each site.

Rows label output states and columns label inputs. For the forward exchange, compare row $|0,1\rangle$ and column $|1,0\rangle$ to get $+i$. For the reverse exchange, compare row $|1,0\rangle$ and column $|0,1\rangle$ to get $-i$.

```@example anyon-exchange
forward, forward_swapped = a1 * second', second' * a1
reverse, reverse_swapped = second * a1', a1' * second
@assert forward[:, low] ≈ im * forward_swapped[:, low] # hide
@assert reverse[:, low] ≈ -im * reverse_swapped[:, low] # hide

site1, site2 = findfirst(==((1, 0)), labels), findfirst(==((0, 1)), labels)
(; forward = forward[site2, site1] / forward_swapped[site2, site1],
   reverse = reverse[site1, site2] / reverse_swapped[site1, site2])
```

The two matrix elements have ratios $i$ and $-i$ at $\theta=\pi/2$. In the forward comparison, the site-2 creation phase depends on whether the particle on site 1 has already been removed.

## Compare with a mode algebra

`multiparticle(π/2, 2)` gives the same two-site ladder actions. Use the same occupation labels to compare each ladder matrix with the diagonal-phase construction above.

```@example anyon-exchange
ordered = multiparticle(π/2, 2; name=:ordered_anyons)
wrapped_matrix(op) = ComplexF64.(numerical.(operator_matrix(op, ordered.fock; labels)))
@assert wrapped_matrix(ordered.a[1]) ≈ a1 # hide
@assert wrapped_matrix(ordered.a[2]) ≈ second # hide
state = ordered.fock(1 => 1, 2 => 1)
lowered = simplify(ordered.a[2] * state)
@assert lowered == -im * ordered.fock(1 => 1) # hide
lowered
```

## Double occupation at a phase of minus one

At $\theta=\pi$ the exchange phase between sites becomes $-1$ in either direction. On each site the bosonic occupation ladder is still available. This is the [pseudofermion limit](https://arxiv.org/pdf/1604.02466#page=3). Apply the site-2 creation operator twice to the vacuum, then compare with the same calculation using fermion modes.

```@example anyon-exchange
pseudo = a2(1)
@assert (a1 * pseudo')[:, low] ≈ -(pseudo' * a1)[:, low] # hide
@assert (pseudo * a1')[:, low] ≈ -(a1' * pseudo)[:, low] # hide
vacuum = findfirst(==((0, 0)), labels)
double_site2 = findfirst(==((0, 2)), labels)
double_amplitude = (pseudo' * pseudo')[double_site2, vacuum]

fermions = FermionModes(:fermion_sites, 2)
create2 = fermions.c(2)'
fermion_double = simplify(create2 * create2 * fermions.vacuum)
@assert double_amplitude ≈ sqrt(2) # hide
@assert fermion_double == simplify(0 * fermions.vacuum) # hide
(; pseudofermion = double_amplitude, fermion = fermion_double)
```

The amplitude $\sqrt{2}$ tells us that two particles can occupy site 2.
The fermion result vanishes. The wrapper lets you choose the same angle
and limit the local occupation to one.

```@example anyon-exchange
uncapped = multiparticle(π, 2; name=:uncapped_pi)
capped = multiparticle(π, 2; max_occupation=1, name=:capped_pi)
allowed = simplify(uncapped.a[2]' * uncapped.a[2]' * uncapped.vacuum)
blocked = simplify(capped.a[2]' * capped.a[2]' * capped.vacuum)
@assert numerical(simplify(uncapped.fock(2 => 2)' * allowed)) ≈ sqrt(2) # hide
@assert blocked == simplify(0 * capped.vacuum) # hide
(; allowed, blocked)
```

What if an exchange can also change the state within a space of possible
fusion outcomes? [Fibonacci braids](fibonacci-braids.md) works through
a two-dimensional example.
