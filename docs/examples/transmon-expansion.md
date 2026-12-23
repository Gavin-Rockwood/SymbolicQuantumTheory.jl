# How does a cosine become a quartic oscillator?

A transmon near the bottom of its Josephson potential behaves approximately like an oscillator. The quartic term shifts its transition and couples different oscillator levels. Starting from the charge Hamiltonian, calculate the shift and check the sign of a capacitive coupling between two modes.

## Match the quadratic terms

At zero offset charge the Hamiltonian is

$$
\hat H=4E_C\hat n^2-E_J\cos(\hat\varphi).
$$

Assume $E_C,E_J>0$ and a deep potential well, $E_J/E_C\gg1$. Let $\hat\varphi=\varphi_0(\hat a+\hat a^\dagger)$ and $\hat n=i n_0(\hat a^\dagger-\hat a)$. The canonical commutator $[\hat\varphi,\hat n]=i$ requires $2\varphi_0 n_0=1$. Matching $4E_C n_0^2=E_J\varphi_0^2/2$ cancels the terms proportional to $\hat a^2$ and $(\hat a^\dagger)^2$ in the quadratic Hamiltonian. Together these conditions give

$$
\varphi_0=\left(\frac{2E_C}{E_J}\right)^{1/4},
\qquad n_0=\left(\frac{E_J}{32E_C}\right)^{1/4},
\qquad \omega_p=\sqrt{8E_CE_J},
$$

where $\omega_p$ is the harmonic level spacing in units with $\hbar=1$.

## Order the quartic polynomial

Keep terms through degree four in the cosine. Substitute the two oscillator expressions, then distribute the product and order the ladder operators. The default `@order a' a` uses their declared commutator during simplification.

```@example example-transmon-expansion
using SymbolicQuantumTheory
using Symbolics: Num, @variables

@algebra Boson begin
    @operator a
    @operator charge :hermitian
    @operator phase :hermitian
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
    @basis fock(n ∈ ℕ₀) begin
        @action a => sqrt(n) * fock(n - 1)
        @action a' => sqrt(n + 1) * fock(n + 1)
    end
end

@variables EC EJ
facts = Relations(positive=(EC, EJ))
φ0 = (2EC / EJ)^(1 // 4)
n0 = (EJ / (32EC))^(1 // 4)
H4 = 4EC * Boson.charge^2 - EJ * power_series(cos(Boson.phase); order=4)
oscillator = substitute(H4, Dict(
    Boson.phase => φ0 * (Boson.a + Boson.a'),
    Boson.charge => im * n0 * (Boson.a' - Boson.a)))
ordered = simplify(expand(oscillator), facts);
```

The quartic term is $-E_C(\hat a+\hat a^\dagger)^4/12$. Its diagonal matrix element at occupation $n$ is $-E_C(6n(n-1)+12n+3)/12$, because only terms with equal numbers of raising and lowering operators return to $|n\rangle$. Taking the difference at $n=1$ and $n=0$ gives $-E_C$.

```@example example-transmon-expansion
vacuum, first_excited, second_excited = Boson.fock(0), Boson.fock(1), Boson.fock(2)
e0 = simplify(vacuum' * ordered * vacuum, facts)
e1 = simplify(first_excited' * ordered * first_excited, facts)
gap = simplify(e1 - e0, facts)
off_diagonal = simplify(second_excited' * ordered * vacuum, facts)
@assert isequal(gap, sqrt(8EC * EJ) - EC) # hide
@assert iszero(simplify(off_diagonal + EC * sqrt(Num(2)) / 2, facts)) # hide
QExpr(gap)
```

The gap $\sqrt{8E_CE_J}-E_C$ is a first-order estimate in the quartic perturbation. Check the matrix element between the vacuum and the second excited state.

```@example example-transmon-expansion
QExpr(off_diagonal)
```

The matrix element $\langle2|\hat H_4|0\rangle=-E_C/\sqrt2$ shows that the quartic operator mixes levels. Diagonal occupation energies alone omit that mixing. Predict what lowering $E_J/E_C$ does to the estimate. The wavefunctions extend farther from the bottom of the well, so higher orders in the cosine become more important.

## Check the signs between two modes

A capacitive interaction $k\hat n_1\hat n_2$ contains two factors of $i$. Expanding the two differences gives a positive amplitude for exchange and a negative amplitude for creating two excitations, assuming $k>0$. Both amplitudes have magnitude $k n_{0,1}n_{0,2}$. Use local positivity facts to collect the fourth roots of the two scales.

```@example example-transmon-expansion
q1, q2 = Boson(:q1), Boson(:q2)
@variables EC2 EJ2 k
coupling_facts = Relations(positive=(EC, EJ, EC2, EJ2, k))
n02 = (EJ2 / (32EC2))^(1 // 4)
interaction = substitute(k * q1.charge * q2.charge, Dict(
    q1.charge => im * n0 * (q1.a' - q1.a),
    q2.charge => im * n02 * (q2.a' - q2.a)))
coupling = simplify(expand(interaction), coupling_facts)
exchange = coefficient(coupling, q1.a' * q2.a; relations=coupling_facts)
pair = coefficient(coupling, q1.a' * q2.a'; relations=coupling_facts)
@assert iszero(simplify(exchange + pair, coupling_facts)) # hide
@assert numerical(substitute(exchange, Dict(EC => 1, EC2 => 1, EJ => 32, EJ2 => 32, k => 1))) ≈ 1 # hide
QExpr(exchange)
```

The exchange operator raises one mode and lowers the other. Compare its coefficient with the term that raises both modes.

```@example example-transmon-expansion
QExpr(pair)
```

The two coefficients have equal magnitude and opposite signs. The [tunable coupler example](coupler.md) follows both types of coupling through virtual paths. See [local relations](../core/relations.md) for how the positivity facts are scoped.

To repeat the quartic calculation on another transmon, [build a reusable procedure](../guide/procedures.md) that extracts the transition frequency and anharmonicity.
