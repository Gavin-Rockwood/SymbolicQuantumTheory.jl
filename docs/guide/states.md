# Choose a basis or an eigenfamily

Knowing an energy eigenvalue can tell you how an operator acts without giving you all the overlaps between states. Choose a family declaration according to the information you have.

| Declaration | Information supplied |
| --- | --- |
| `@family` | A ket for each admissible tuple of labels |
| `@eigenfamily` | Nonzero eigenkets with at least one declared eigenvalue law |
| `@basis` | An orthonormal family whose closed span is the chosen space |

A basis supplies unit norms and orthogonal overlaps. You can use `@normalized` or `@orthonormal` to supply that property to a general or spectral family. Labels may depend on earlier labels, as in the [angular momentum example](../examples/angular-momentum.md).

## Compare two energy levels

Suppose each of two energies has two branches. The labels `energy` and `branch` distinguish the states. The declared energy operator is Hermitian, so states with different energy eigenvalues are orthogonal.

```@example guide-states
using SymbolicQuantumTheory

@algebra Spectrum begin
    @operator A :hermitian
    @eigenfamily level(energy ∈ 1:2, branch ∈ 0:1) begin
        @eigen A => energy
    end
end

ψ = Spectrum.level(1, 0)
ϕ = Spectrum.level(1, 1)
χ = Spectrum.level(2, 0)
different = simplify(ψ' * χ)
@assert simplify(Spectrum.A * χ) == 2 * χ # hide
@assert different == 0 # hide
different
```

Now switch the energy-two state for the other branch at energy one. Equal eigenvalues alone leave the overlap undetermined. The package keeps it in bra-ket form.

```@example guide-states
same_energy = simplify(ψ' * ϕ)
@assert !(same_energy isa Number) # hide
same_energy
```

## Identify a basis by name

Different bases on one system can use the same label for different states. Here the two bases are named after their spin axes. A call with `basis=:z` is equivalent to the qualified family accessor. By contrast, `ket(:ψ, Qubit.space)` names a general ket. That name supplies no basis label, normalization or eigenvalue.

```@example guide-states
@algebra Qubit HilbertSpace(:qubit; dimension=2) begin
    @basis z(n ∈ 0:1) begin end
    @basis x(n ∈ 0:1) begin end
end

z0 = Qubit.z(0)
x0 = Qubit.x(0)
@assert z0 == ket(0, Qubit; basis=:z) # hide
@assert z0 != x0 # hide
simplify(z0' * x0)
```

The cross-basis overlap stays symbolic because the declaration does not give the relationship between the two bases. Learn to specify that relationship in [basis changes and operator matrices](representations.md).

## Add a family after declaring an operator

Suppose you receive an operator from another calculation and learn its eigenvalues later. You can build a family directly. The last argument to `EigenFamily` maps each label to its eigenvalue. Here the label itself is the eigenvalue.

```@example guide-states
T = operator(:T, Spectrum.space)
levels = EigenFamily(:energy, T, 1:2, n -> n)
@assert simplify(T * levels(2)) == 2 * levels(2) # hide
simplify(T * levels(2))
```

For a single named eigenstate use `eigenket(:u, T, 2)`. For a family without an eigenvalue law use `StateFamily(:trial, Spectrum.space, 1:2)`. Neither construction supplies a complete basis. To make the energy family available on an algebra, `with_family(Spectrum, levels)` returns a new instance. Use the members of that instance together so they share the added rules.

See [inner products and adjoints](../core/adjoints.md) for the pairing that defines the overlap.

For states labeled by occupations on multiple sites, see [Boson and fermion modes](many-body.md).

## Leave the eigenvalues symbolic

Use `eigenket(:u, H)` to declare one nonzero eigenstate of an operator. Its norm and the rest of the spectrum remain unspecified. Read its unknown eigenvalue with `eigenvalue(H, u)`.

An indexed declaration adds more information. By default, `index=n` describes a complete orthonormal family. Its eigenvalue depends on the same label, so substituting a value for `n` selects both a state and its energy.

```@example guide-states
using Symbolics: @variables
@variables n m
H = observable(:H, HilbertSpace(:atom))
state(i) = eigenket(:level, H; index=i)
u = state(n)
ε = eigenvalue(H, u)
@assert simplify(H * u) == ε * u # hide
@assert isequal(simplify(u' * state(m)), delta(n, m)) # hide
simplify(H * u)
```

For a known energy use `eigenket(:level, H, E; index=n)`. If only a subset of the levels is known, set `completeness=false`. Set `orthonormal=false` separately when overlaps are unknown. Inside an algebra, writing `@eigen H` without a right-hand side gives an unknown eigenvalue while preserving the guarantees of the enclosing family.

A complete orthonormal family resolves the identity. Weight each projector by its energy to reconstruct the Hamiltonian. The sum infers its domain from the family and stays symbolic until you call `simplify`.

```@example guide-states
spectral = sum(ε * u * u', n)
@assert simplify(spectral) == H # hide
spectral
```

A [restricted sum](sums.md) covers only the selected labels. Distinct labels with equal energies still contribute separate projectors. See how a weak interaction can split such a pair in [effective Hamiltonians](effective.md).
