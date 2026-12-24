# Where does the dispersive shift of a Kerr oscillator come from?

A weak static force connects adjacent number states. The oscillator's Kerr term makes the energy gap depend on the starting occupation, so the shift at occupation two can differ from the shift of the vacuum. Calculate both without selecting a global cutoff.

## Find the virtual neighbors

Write $E_n=\omega n+Kn(n-1)/2$ for the unperturbed energy. The force is $g\hat V$, with $\hat V=\hat a+\hat a^\dagger$. From $|n\rangle$, the annihilation and creation operators reach $|n-1\rangle$ and $|n+1\rangle$. The second-order shift comes from a trip to a neighbor and back.

$$
\begin{aligned}
E_n-E_{n-1}&=\omega+K(n-1),&
\left|\langle n-1|\hat V|n\rangle\right|^2&=n,\\
E_n-E_{n+1}&=-(\omega+Kn),&
\left|\langle n+1|\hat V|n\rangle\right|^2&=n+1.
\end{aligned}
$$

The energy correction is $g^2$ times the following coefficient. At $n=0$ the downward process is absent, since the annihilation operator kills the vacuum.

$$
\delta E_n^{(2)}=
\frac{n}{\omega+K(n-1)}
-\frac{n+1}{\omega+Kn}.
$$

## Compute the shifts

Declare the number operator and the ladder rules. Request occupations zero and two using `occupation`. The solver follows the rules from the requested levels through the specified order, so it includes the path from two to three even though three is outside the requested set.

```@example example-kerr
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra KerrMode begin
    @operator N :hermitian
    @operator a create
    @adjoints a => create
    @basis number(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * number(n - 1)
        @action create => sqrt(n + 1) * number(n + 1)
    end
end

@variables g
mode = KerrMode(:mode)
ω, K = 4, 2
H0 = ω * mode.N + (K // 2) * (mode.N^2 - mode.N)
V = mode.a + mode.create
selected = (basis=mode.number, levels=(0, 2))
sw = schrieffer_wolff(H0, V; occupation=selected, parameter=g, order=2);
```

The Hamiltonian coefficient tuple starts at degree zero, so its third entry multiplies $g^2$. For occupation two, the two denominators are $6$ and $-8$. The two contributions sum to $2/6-3/8=-1/24$, while the vacuum shift is $-1/4$.

```@example example-kerr
H2 = sw.hamiltonian_coefficients[3]
shift(n) = simplify(mode.number(n)' * H2 * mode.number(n))
@assert shift(0) ≈ -1 // 4 # hide
@assert shift(2) ≈ -1 // 24 # hide
@assert frame_transform(H0 + g * V, sw) == sw.effective_hamiltonian # hide
(vacuum=shift(0), occupation_two=shift(2))
```

The operator returned by the solver is represented on the finite set of visited levels. The requested entries include the virtual paths needed through degree two. Other entries near the boundary of that set describe the compressed calculation. Perturbation theory also requires $g$ times the ladder amplitude to be small compared with the corresponding nonzero gap.

## Dress the vacuum number measurement

Use the same transformation to express the number observable in this frame. Its vacuum expectation now contains $g^2/\omega^2$, arising from the virtual amplitude for $|1\rangle$.

```@example example-kerr
vacuum = mode.number(0)
dressed_N = transform(mode.N, sw)
vacuum_number = simplify(vacuum' * dressed_N * vacuum)
@assert iszero(simplify(vacuum_number - g^2 / ω^2)) # hide
vacuum_number
```

## Check the dressed vacuum directly

The first-order amplitude of $|1\rangle$ is $-g/\omega$. Its squared magnitude gives the same vacuum number as above. To keep the state normalized through second order, the vacuum amplitude decreases by $g^2/(2\omega^2)$. The energy coefficient at degree two agrees with the Schrieffer–Wolff shift.

```@example example-kerr
dressed = perturbation(H0, V, vacuum; parameter=g, order=2)
@assert dressed.energy_coefficients[3] ≈ shift(0)
@assert simplify(mode.number(1)' * dressed.state_coefficients[2]) == -1 // ω # hide
@assert simplify(vacuum' * dressed.state_coefficients[3]) == -1 // (2ω^2) # hide
dressed.state
```

The dressed vacuum spans one retained state. Its number measurement is the single entry of the transformed observable. The solver keeps terms through degree two, so products of higher total degree drop out.

```@example example-kerr
number = only(transform(mode.N, dressed))
@assert iszero(simplify(number - vacuum_number)) # hide
number
```

**Try the harmonic limit.** Set $K=0$. Predict the two second-order coefficients before recomputing them. The terms have the same gap magnitude, and $n-(n+1)=-1$, so both shifts become $-1/\omega$.

The [effective Hamiltonians guide](../guide/effective.md) describes when to use occupation-dependent denominators. The [ladder example](oscillator.md) follows the local actions at the vacuum.
