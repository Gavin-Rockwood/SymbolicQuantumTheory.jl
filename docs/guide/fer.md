# The Fer expansion

Consider a qubit driven along $X$ while a second drive along $Y$
ramps up. The pulse lasts one time unit. In units with $\hbar=1$,

$$
H(t)=g(X+tY),\qquad 0\le t\le 1.
$$

The pulse areas are $g$ and $g/2$. Using just those areas gives
one rotation, $\exp[-ig(X+Y/2)]$. It would give the same gate if
we played the ramp backwards. The real gates differ because $X$ and
$Y$ do not commute.

## Keep the first correction as a rotation

Start with the held propagator. The order counts powers of the
Hamiltonian, which here are powers of $g$.

```@example guide-fer
using SymbolicQuantumTheory
using Symbolics: @variables
using LinearAlgebra: I, norm

@algebra RampSpin HilbertSpace(:ramp_spin; dimension=2) begin
    @operator X :hermitian
    @operator Y :hermitian
end

@variables t g
H = g * (RampSpin.X + t * RampSpin.Y)
U = propagator(H, (0, 1); time=t)
gate2 = evaluate_integrals(fer(U; order=2))
```

Fer writes the gate as $e^{F_1}e^{F_2}\cdots$. To see what the
second factor does, put $A(t)=-iH(t)$ and integrate once to get
$F_1(t)=\int_0^t A(s)\,ds$. Removing this rotation leaves a leading
correction $-[F_1(t),A(t)]/2$. Integrating it gives the two exponents
through degree two.

$$
\begin{aligned}
F_1(1)&=-ig(X+Y/2),\\
F_2(1)&=-\frac12\int_0^1 [F_1(t),A(t)]\,dt
       =\frac{g^2}{12}[X,Y].
\end{aligned}
$$

For Pauli matrices $[X,Y]=2iZ$, so the correction rotates around
$Z$. The rightmost exponential acts on a ket first. Check that order
by comparing the compiled result to the two rotations.

```@example guide-fer
x = [0 1; 1 0]
y = [0 -im; im 0]
z = [1 0; 0 -1]
operators = Dict(RampSpin.X => x, RampSpin.Y => y)
gate = SymbolicQuantumTheory.compile(gate2, RampSpin, operators; free_parameters=(g,))

strength = 0.4
area = exp(-im * strength * (x + y/2))
correction = exp(im * strength^2 * z / 6)
@assert gate(strength) ≈ area * correction
@assert gate(strength)' * gate(strength) ≈ I
gate(strength)
```

At the same degree, Magnus returns $e^{F_1+F_2}$.
Both gates agree through $g^2$. Their higher powers generally differ.
For Hermitian drives, both preserve unitarity even when the gate
approximation still needs improvement.

## Check the error as the drive weakens

Use a fine time grid for an independent reference. Each time step
multiplies on the left because it happens later. Compare both
approximations using the Frobenius norm of the matrix difference.

```@example guide-fer
function reference(strength, steps)
    dt = 1 / steps
    result = Matrix{ComplexF64}(I, 2, 2)
    for k in 1:steps
        midpoint = (k - 0.5) * dt
        result = exp(-im * dt * strength * (x + midpoint * y)) * result
    end
    result
end

errors = map([0.4, 0.2, 0.1]) do amplitude
    target = reference(amplitude, 2048)
    first = exp(-im * amplitude * (x + y/2))
    (; amplitude, area_error=norm(first - target),
       fer_error=norm(gate(amplitude) - target))
end
@assert norm(reference(0.4, 1024) - reference(0.4, 2048)) < 1e-7 # hide
@assert all(e -> e.fer_error < e.area_error, errors) # hide
for row in errors
    println(round.(collect(values(row)); sigdigits=4))
end
```

Each row gives the amplitude, the area error and the second-order Fer
error. Halving the amplitude reduces the area error by about four and
the second-order Fer error by about eight. The compiled gate reuses
the same scalar integrals at all three amplitudes.

## Choose the order

Each new factor removes the leading part of the remaining evolution.
The first three exponents can start at degrees one, two and four.
Here `order=3` adds a cubic correction to the second exponent.
Even at degree four this ramp needs only two factors. Its leading
correction always points along $Z$, so it commutes with itself at
different times. Adding a drive along a third axis can change that.
For a drive along a single fixed axis all commutators vanish, and one
exponential is exact at every positive order.

Use `fer` on **one held interval** with fixed operators and scalar
envelopes. For shaped pulses whose integrals stay symbolic, pass the
held result to the [scalar integrator](representations.md#Reuse-a-smooth-pulse-across-amplitudes).
The solver integrates scalar coefficients and the compiler assembles
the ordered rotations. Increase the Fer order and tighten the scalar
solver tolerance separately to check both sources of error.

For larger exact calculations, `fer` and `evaluate_integrals` each
have their own `max_terms` budget. If the expansion succeeds and
polynomial integration exceeds its budget, increase just the latter,
for example with `evaluate_integrals(result; max_terms=32768)`.
