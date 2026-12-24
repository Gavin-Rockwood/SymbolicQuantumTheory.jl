# Local spin commutators

Do you need the number of spins to evaluate a commutator? In units where $\hbar=1$, two spin components on the same site satisfy $[S^x_i,S^y_i]=\mathrm i S^z_i$. Components on distinct sites commute. The Kronecker delta puts both cases in one rule.

$$
[S^x_i,S^y_j]=\mathrm i\,\delta_{ij}S^z_i.
$$

The labels `i` and `j` in the declaration stand for whichever arguments appear in the commutator. Julia's `im` is the imaginary unit.

```@example indexed-spins
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra LocalSpin begin
    @operator Sx(i) :hermitian
    @operator Sy(i) :hermitian
    @operator Sz(i) :hermitian
    @commutators begin
        [Sx(i), Sy(j)] => im * delta(i,j) * Sz(i)
    end
end
```

Compare indices $2,2$ and $2,3$. Then leave both indices symbolic and supply an equation saying they name the same site.

```@example indexed-spins
@variables i j
same = simplify(commutator(LocalSpin.Sx(2), LocalSpin.Sy(2)))
different = simplify(commutator(LocalSpin.Sx(2), LocalSpin.Sy(3)))
bracket = commutator(LocalSpin.Sx(i), LocalSpin.Sy(j))
symbolic = simplify(bracket)
same_site = Relations(equations=(Equation(j,i),))
resolved = simplify(bracket, same_site)
@assert same == im * LocalSpin.Sz(2) # hide
@assert different == simplify(0 * operator(identitymap(LocalSpin.space))) # hide
@assert symbolic == im * delta(i,j) * LocalSpin.Sz(i) # hide
@assert resolved == im * LocalSpin.Sz(i) # hide
@assert free_indices(sum(symbolic, i, 1:3)) == Set((j,)) # hide
(; same, different, symbolic, resolved)
```

With labels $2,3$, the delta vanishes and the zero still has the spin system's operator endpoints. With free labels $i,j$, the delta records the unresolved comparison. The equation in `same_site` resolves it for that call.

Summing over `i` with `sum(symbolic, i, 1:3)` binds that label and leaves `j` free. See [sums and free indices](../guide/sums.md) for how to work with the resulting expression.

The long form `commutator(Sx(i), Sy(j))` also works on the left of this rule. To specify a sum of the two orders instead of their difference, use `anticommutator(A(i), B(j))` in the same section. A scalar result such as `delta(i,j)` multiplies the identity on the system.
