# Which exchange terms should the transformation keep?

Two modes can swap excitations or create a pair. A swap leaves the total occupation unchanged. Pair creation and annihilation change it by two. Use the total occupation as a charge to keep the swap and remove the pair terms from the first-order Hamiltonian.

## Separate swaps from pair transitions

Let $\hat H_0=E_x\hat N_x+E_y\hat N_y$. The swap operator $\hat T=\hat a_x^\dagger\hat a_y$ has energy gap $E_x-E_y$ and charge gap zero. The pair operator $\hat P=\hat a_x^\dagger\hat a_y^\dagger$ has energy gap $E_x+E_y$ and charge gap two. Their adjoints reverse each gap.

The same operator algebra describes both transitions. Start with a perturbation that contains both, then choose two different retained sectors.

```@example example-exchange
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Mode begin
    @operator N :hermitian
    @operator a create
    @adjoints a => create
    @commutators begin
        [N, a] => -a
        [N, create] => create
        [a, create] => 1
    end
    @products begin
        create * a => N
    end
end

@variables Ex Ey g
x, y = Mode(:x), Mode(:y)
H0 = Ex*x.N + Ey*y.N
swap = x.create * y.a
pair = x.create * y.create
exchange = swap + swap'
V = exchange + pair + pair'
Ntotal = x.N + y.N
```

## Keep transitions that conserve total occupation

Without a charge, the default algebraic calculation keeps only transitions with zero energy gap. Assume all the nonzero denominators used through second order are available. The second-order commutators can generate terms with gaps $2E_x$ or $2E_y$, so include these as well as the original swap and pair gaps.

```@example example-exchange
pair_facts = Relations(; assumptions=(Assumption(Ex + Ey, Nonzero()),
                                      Assumption(2Ex, Nonzero()),
                                      Assumption(2Ey, Nonzero())))
all_facts = extend(pair_facts, Assumption(Ex - Ey, Nonzero()))
eliminated = schrieffer_wolff(H0, V; parameter=g, relations=all_facts)
retained = schrieffer_wolff(H0, V; parameter=g, conserve=(Ntotal,), relations=pair_facts)
@assert frame_transform(H0, V, retained) == retained.effective_hamiltonian # hide
retained.hamiltonian_coefficients[2]
```

The first-order term in the retained Hamiltonian is $\hat T+\hat T^\dagger$. The pair transitions leave the number sector and are absent at this order. In the default calculation, the first-order coefficient vanishes because both kinds of transition have nonzero energy gaps.

```@example example-exchange
@assert isempty(terms(eliminated.hamiltonian_coefficients[2]; proportional_to=swap)) # hide
@assert isempty(terms(retained.hamiltonian_coefficients[2]; proportional_to=pair)) # hide
@assert isempty(terms(retained.hamiltonian_coefficients[2]; proportional_to=x.a * y.a)) # hide
@assert retained.hamiltonian_coefficients[2] == exchange # hide
retained.effective_hamiltonian
```

The second-order terms can still shift the diagonal levels, because a pair can be created and then annihilated. This is the same virtual-transition mechanism as in the [detuned qubit pair](dispersive.md).

**Try retaining a nearly resonant swap.** Predict whether `conserve=(Ntotal,)` requires you to divide by $E_x-E_y$ at first order. It keeps the swap, so this divisor is unnecessary. The pair process still uses $E_x+E_y$ when it is eliminated. To see how a harmonic drive changes the resonance condition, read [driven exchange](driven.md).
