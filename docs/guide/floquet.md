# Floquet–Magnus and micromotion

Suppose a drive repeats every unit of time. Its average over a cycle
is zero. Does the qubit return to its initial state when you switch
the drive off after a quarter cycle?

Start with a drive along a single axis,
$H(t)=[I_0\cos(2\pi t)+Q_0\sin(2\pi t)]X$, with $\hbar=1$.
Here $I_0$ and $Q_0$ are independent, constant amplitudes.
All values of $H(t)$ commute, so the first Magnus term gives the
exact evolution. Over a full cycle the two quadratures each
integrate to zero.

```@example guide-floquet
using SymbolicQuantumTheory
using Symbolics: @variables
using LinearAlgebra: I, norm

@algebra PeriodicQubit HilbertSpace(:periodic_qubit; dimension=2) begin
    @operator X :hermitian
    @operator Y :hermitian
end

@variables t I₀ Q₀
q = PeriodicQubit
T = 1.0
ω = 2π / T
H = (I₀ * cos(ω*t) + Q₀ * sin(ω*t)) * q.X
F = floquet_magnus(H; time=t, period=T, origin=0, order=1)
F.hamiltonian
```

## Stop partway through a cycle

`F.hamiltonian` is the effective Hamiltonian $H_F$ for a whole
cycle. The motion within a cycle is called *micromotion*. At a quarter
cycle, each quadrature has area $1/(2\pi)$ before multiplying by its
amplitude. The qubit has therefore picked up a rotation even though
$H_F=0$.

```@example guide-floquet
x = [0 1; 1 0]
y = [0 -im; im 0]
operators = Dict(q.X => x, q.Y => y)

quarter = SymbolicQuantumTheory.compile(F.micromotion(T/4), q, operators;
                  free_parameters=(I₀, Q₀))
@assert quarter(0.6, 0.2) ≈ exp(-im * (0.6 + 0.2) / ω * x) # hide
quarter(0.6, 0.2)
```

The same compiled expression accepts new amplitudes. For instance,
`quarter(0.6, -0.6)` gives the identity because the two areas cancel.

```@example guide-floquet
@assert quarter(0.6, -0.6) ≈ I # hide
quarter(0.6, -0.6)
```

## Start at a different phase

The `origin` $r$ fixes the point in the cycle where $P(r)=I$.
For $s=(t-r)\bmod T$, SQT computes

$$
H_F=\frac{i\hbar}{T}\Omega(r+T,r), \qquad
P(t)=e^{\Omega(r+s,r)}e^{iH_F s/\hbar}.
$$

Here $\Omega$ is the Magnus generator. SQT uses the same truncation
order for the full and partial cycles. The factor on the right removes
the evolution already accounted for by $H_F$ during the partial cycle.

To propagate from $a$ to $b$, first undo the initial micromotion,
evolve for the actual duration and restore the final micromotion.

$$
U(b,a)=P(b)e^{-iH_F(b-a)/\hbar}P^\dagger(a).
$$

Start a quarter cycle into the drive and stop at two and a half cycles.
Two complete cycles contribute zero area. In the remaining quarter
cycle, the cosine contributes $-I_0/\omega$ and the sine contributes
$Q_0/\omega$. With the amplitudes below, dropping $P^\dagger(a)$
would reverse the direction of the rotation.

```@example guide-floquet
a, b = T/4, 2.5T
gate = SymbolicQuantumTheory.compile(propagator(F, (a, b)), q, operators;
               free_parameters=(I₀, Q₀))
@assert gate(0.6, 0.2) ≈ exp(-im * (0.2 - 0.6) / ω * x)
gate(0.6, 0.2)
```

You can also vary the times without rebuilding the model. When the
endpoints are symbolic, the expression retains a remainder modulo $T$
for each one. The compiled function evaluates those remainders when
you supply the times.

```@example guide-floquet
@variables start_time stop_time
sweep = SymbolicQuantumTheory.compile(propagator(F, (start_time, stop_time)), q, operators;
                free_parameters=(start_time, stop_time, I₀, Q₀))
@assert sweep(a, b, 0.6, 0.2) ≈ gate(0.6, 0.2) # hide
@assert sweep(-T/4, T/4, 0.6, 0.2) ≈ exp(-im * 1.2 / ω * x) # hide
sweep(-T/4, T/4, 0.6, 0.2)
```

The last interval is symmetric about zero, so the sine contributes
nothing. The cosine contributes $2I_0/\omega$.

For repeated gate predictions, build the model and call `SymbolicQuantumTheory.compile` once.
Julia also compiles code on the first call to `sweep`. Measure that
setup cost separately from the time spent updating amplitudes.

## Check the approximation over many cycles

Now let the drive rotate between two axes. With
$H(t)=g[\cos(\omega t)X+\sin(\omega t)Y]$, the average still vanishes.
Rotations about $X$ and $Y$ do not commute. The second Magnus term
therefore produces a nonzero effective Hamiltonian. For the Pauli
matrices above and $r=0$, it is $-g^2 Z/\omega$.

```@example guide-floquet
g = 0.5
circular = g * (cos(ω*t) * q.X + sin(ω*t) * q.Y)
second = floquet_magnus(circular; time=t, period=T, order=2)
z = [1 0; 0 -1]
effective = SymbolicQuantumTheory.compile(second.hamiltonian, q, operators)()
@assert effective ≈ -(g^2 / ω) * z # hide
effective
```

We can check this example independently. In the frame defined by
$R(t)=\exp(-i\omega t Z/2)$, the Hamiltonian is constant,
$gX-\omega Z/2$. Transform back at both endpoints to get an exact
reference gate.

```@example guide-floquet
R(t) = exp(-im * ω * t / 2 * z)
reference(a, b) = R(b) * exp(-im * (b-a) * (g*x - ω*z/2)) * R(a)'

function errors(order)
    model = floquet_magnus(circular; time=t, period=T, order)
    start = 0.125T
    return map((1, 10, 100)) do cycles
        stop = (cycles + 0.375) * T
        predicted = SymbolicQuantumTheory.compile(propagator(model, (start, stop)), q, operators)()
        norm(predicted - reference(start, stop))
    end
end

gate_errors = [errors(n) for n in 1:4]
@assert all(gate_errors[4][j] < gate_errors[2][j] for j in 1:3) # hide
[(order=n, errors=round.(gate_errors[n]; sigdigits=3)) for n in 1:4]
```

Each row gives the Frobenius norm of the gate error for 1, 10 and
100 complete periods followed by a quarter cycle. At order four the
error grows from about $0.00017$ to $0.0031$ across those durations.
A small frequency error accumulates phase over repeated cycles. Check convergence at
the longest gate duration you intend to use. The `order` counts
Magnus terms, with order one giving the time average.

## When to use a periodic model

Use `floquet_magnus` for a Hermitian Hamiltonian with finitely many
harmonics at integer multiples of $2\pi/T$. The period must be positive.
A longer period that contains several repeats is also valid. SQT accepts
orders 1 through 4 and defaults to 2. For a large number of harmonics or
operators, the `max_terms` budget limits the calculation.

To keep the same effective Hamiltonian when you shift the clock of the
entire drive, see [the van Vleck expansion](van-vleck.md). It places the
dependence on the starting phase in a periodic change of basis.

If the drive frequency is symbolic, you can give SQT the period and a
local fact that establishes its sign.

```@example guide-floquet
@variables ν
facts = Relations(positive=(ν,))
tone = floquet_magnus(cos(ν*t) * q.X; time=t, period=2π/ν,
                      order=1, relations=facts)
@assert SymbolicQuantumTheory.compile(tone.hamiltonian, q, operators)() == zeros(2, 2) # hide
tone.hamiltonian
```

A Gaussian envelope changes from cycle to cycle. For that case, use
[interaction-picture evolution](rotating.md#Keep-a-smooth-pulse-in-the-interaction-picture)
and [compile the scalar integrals](representations.md#Reuse-a-smooth-pulse-across-amplitudes).
If you deliberately approximate the envelope by constant segments, use
the original clock for every segment and include the last short interval.
