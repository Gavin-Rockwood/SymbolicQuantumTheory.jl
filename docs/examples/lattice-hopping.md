# How do bosons hop along a lattice?

Put four bosons on the middle site of a three-site chain. How strongly does the Hamiltonian couple that state to one with a boson on its left neighbor? Use the lattice to select the hopping terms and the occupation rules to calculate the coefficient.

## Choose which sites are neighbors

`Lattice(3)` is the open chain with bonds $(1,2)$ and $(2,3)$. `Lattice(3; periodic=true)` also connects sites 3 and 1. More generally, `Lattice((nₓ, nᵧ, …))` builds a rectangular grid with the first coordinate varying fastest. Add `periodic=true` to wrap the boundaries or use `Lattice(n, edges)` for your own list of connections. `sites(L)` gives the linear site labels and `bonds(L)` lists each undirected connection once.

For a bond $(i,j)$, $\hat a_i^\dagger\hat a_j$ moves a boson from $j$ to $i$. Include the adjoint term to allow hopping in the other direction. With hopping strength $-1$, the two terms for each bond enter with coefficient $-1$. The Julia generator iterates the bond list. A [bound sum over both site indices](../guide/many-body.md#Bind-the-site-indices) includes every ordered pair, including the diagonal.

```@example example-lattice-hopping
using SymbolicQuantumTheory

chain = Lattice(3)
@assert collect(sites(chain)) == [1, 2, 3] # hide
@assert Set(bonds(chain)) == Set(((1, 2), (2, 3))) # hide
b = BosonModes(:chain, chain)

hopping(b, lattice) =
    -sum(b.a[i]' * b.a[j] + b.a[j]' * b.a[i] for (i, j) in bonds(lattice))
H = hopping(b, chain)
H
```

All three modes act on one system. The occupation `b.fock(2 => 4)` places four bosons on site 2 and leaves the two other sites empty.

## Follow one hop

In the hop to the left, annihilation at site 2 contributes $\sqrt{4}$. Creation at the empty site 1 contributes $\sqrt{1}$. The resulting coefficient is $-\sqrt{4}\sqrt{1}=-2$. The right hop gives the same coefficient.

```@example example-lattice-hopping
center = b.fock(2 => 4)
left = b.fock(1 => 1, 2 => 3)
right = b.fock(2 => 3, 3 => 1)
moved = simplify(H * center)
@assert simplify(left' * moved) == simplify(right' * moved) == -2 # hide
moved
```

Use `operator_matrix` to select the three occupation labels in the order left, center, right. Each column contains the amplitudes for the selected outputs from that column's input state. The matrix is a selection from the four-particle sector, which also contains other occupations.

```@example example-lattice-hopping
labels = [(1, 3, 0), (0, 4, 0), (0, 3, 1)]
open_matrix = operator_matrix(H, b.fock; labels)
@assert open_matrix == [0 -2 0; -2 0 -2; 0 -2 0] # hide
open_matrix
```

Predict what happens when the chain closes into a ring. The hop between sites 1 and 3 now couples the left and right states directly. It moves one boson between an occupied site and an empty site, so its coefficient is $-1$.

```@example example-lattice-hopping
ring_matrix = operator_matrix(hopping(b, Lattice(3; periodic=true)), b.fock; labels)
@assert ring_matrix == [0 -2 -1; -2 0 -2; -1 -2 0] # hide
ring_matrix
```

The lattice selects the allowed hops and the occupations determine their amplitudes. For fermionic signs and symbolic site sums, see [Boson and fermion modes](../guide/many-body.md).
