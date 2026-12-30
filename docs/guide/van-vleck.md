# The van Vleck expansion

Suppose you know the drive frequency and amplitude, but the gate can
start at any point in the cycle. Which part of the calculation can you
reuse?

The van Vleck expansion gives a constant Hamiltonian $H_{\rm eff}$ and
a periodic change of basis $P(t)$. Shifting the clock of the entire
drive leaves $H_{\rm eff}$ unchanged. The starting phase enters through
$P(t)$. This is useful when the same periodic drive appears at different
times in a gate sequence.

## A qubit in a rotating field

Take $\hbar=1$ and a static splitting of $2d$. A transverse field
of strength $g$ rotates once every $T$ units of time.

$$
H(t)=dZ+g[\cos(\omega t)X+\sin(\omega t)Y],
\qquad \omega=2\pi/T.
$$

```@example guide-van-vleck
using SymbolicQuantumTheory
using Symbolics: @variables
using LinearAlgebra: I, norm

@algebra DrivenSpin HilbertSpace(:driven_spin; dimension=2) begin
    @operator X :hermitian
    @operator Y :hermitian
    @operator Z :hermitian
    @commutators begin
        [X, Y] => 2im * Z
        [Y, Z] => 2im * X
        [Z, X] => 2im * Y
    end
end

@variables t
q = DrivenSpin
T = 1.0
ω = 2π / T
d, g = 0.12, 0.45
drive(θ) = d*q.Z + g*(cos(θ)*q.X + sin(θ)*q.Y)
H = drive(ω*t)
V = van_vleck(H; time=t, period=T, order=2)
nothing # hide
```

The rotating field averages to zero. Its two components do not commute,
so the rotation still shifts the splitting. Through second order in
$1/\omega$, we expect

$$
H_{\rm eff} =
\left(d-\frac{g^2}{\omega}-\frac{2dg^2}{\omega^2}\right)Z.
$$

Check each correction with the Pauli matrices. The diagonal entry
in the first row gives the coefficient of $Z$.

```@example guide-van-vleck
x = [0 1; 1 0]
y = [0 -im; im 0]
z = [1 0; 0 -1]
operators = Dict(q.X => x, q.Y => y, q.Z => z)
matrix(A) = SymbolicQuantumTheory.compile(A, q, operators)()

models = [van_vleck(H; time=t, period=T, order=k) for k in 0:2]
coefficients = [real(matrix(model.hamiltonian)[1,1]) for model in models]
@assert coefficients ≈ [d, d-g^2/ω, d-g^2/ω-2d*g^2/ω^2] # hide
@assert matrix(V.hamiltonian) ≈ coefficients[3] * z # hide
coefficients
```

## Why a whole cycle still needs the kick

The dimensionless Hermitian operator $K(t)$ is called the *kick*.
It generates the periodic change of basis $P(t)=e^{-iK(t)}$.
The van Vleck convention fixes the average of $K(t)$ over one period
to zero. Its value at the start can be nonzero. For this qubit the
leading term is

$$
K(t)=\frac{g}{\omega}
[\sin(\omega t)X-\cos(\omega t)Y]+O(\omega^{-2}).
$$

At $t=0$ the kick points along $-Y$. Check the relation between the
kick and the periodic operator using the full approximation.

```@example guide-van-vleck
K₀ = matrix(V.kick(0))
P₀ = matrix(V.micromotion(0))
@assert K₀ ≈ K₀' # hide
@assert P₀ ≈ exp(-im*K₀)
@assert matrix(V.micromotion(T)) ≈ P₀
round.(K₀; digits=6)
```

Starting from a lab state at time $a$, apply $P^\dagger(a)$, evolve in
the effective basis, then return to the lab basis at $b$.

$$
U(b,a)=P(b)e^{-iH_{\rm eff}(b-a)/\hbar}P^\dagger(a).
$$

Even if $b=a+T$, the two equal changes of basis sit on opposite
sides of the exponential. They can cancel directly only when they
commute with that evolution.

```@example guide-van-vleck
bare = exp(-im*T*matrix(V.hamiltonian))
cycle = matrix(propagator(V, (0, T)))
@assert cycle ≈ P₀ * bare * P₀'
@assert norm(cycle - bare) > 1e-3 # hide
norm(cycle - bare)
```

## Change the starting phase

Advance the whole drive by a quarter cycle. The effective Hamiltonian
stays fixed, while the kick follows the shift. Changing the *relative*
phase between distinct tones can change the effective Hamiltonian.

```@example guide-van-vleck
shifted = van_vleck(drive(ω*t + π/2); time=t, period=T, order=2)
@assert matrix(shifted.hamiltonian) ≈ matrix(V.hamiltonian)
@assert matrix(shifted.kick(0)) ≈ matrix(V.kick(T/4))
matrix(shifted.kick(0))
```

## Compare physical gates

[The Floquet–Magnus convention](floquet.md) chooses $P(r)=I$ at a
reference time $r$. This changes which basis the effective Hamiltonian
uses. To compare the two calculations, give them identical lab
endpoints and check each gate against a known solution.

Here $R(t)=\exp(-i\omega t Z/2)$ makes the rotating field static.
The exact rotating-frame Hamiltonian is $gX+(d-\omega/2)Z$.
Use an interval that crosses zero and ends partway through a cycle.

```@example guide-van-vleck
a, b = -0.125T, 2.375T
R(s) = exp(-im*ω*s/2 * z)
reference = R(b) * exp(-im*(b-a) * (g*x + (d-ω/2)*z)) * R(a)'
F = floquet_magnus(H; time=t, period=T, origin=a, order=3)
gate_error(model) = norm(matrix(propagator(model, (a, b))) - reference)
@assert gate_error(V) < gate_error(first(models)) # hide
(; van_vleck=gate_error(V), floquet_magnus=gate_error(F))
```

These are Frobenius norms of the matrix differences. Vary the order
and duration when checking a model for a particular device.

## Reuse a gate during a sweep

Leave both endpoints and both quadrature amplitudes free. Here the
in-phase amplitude drives the original rotating field. The quadrature
amplitude drives a second field a quarter turn ahead of it.

```@example guide-van-vleck
@variables start_time stop_time I₀ Q₀
in_phase = cos(ω*t)*q.X + sin(ω*t)*q.Y
quadrature = -sin(ω*t)*q.X + cos(ω*t)*q.Y
variable_drive = d*q.Z + I₀*in_phase + Q₀*quadrature
model = van_vleck(variable_drive; time=t, period=T, order=2)
gate = SymbolicQuantumTheory.compile(propagator(model, (start_time, stop_time)), q, operators;
               free_parameters=(start_time, stop_time, I₀, Q₀))
@assert gate(a, b, g, 0.0) ≈ matrix(propagator(V, (a, b))) # hide
@assert gate(a, b, 0.0, 0.0) ≈ exp(-im*(b-a)*d*z) # hide
gate(a, b, g, 0.05)
```

Each call evaluates the scalar coefficients and matrix exponentials.
It reuses the commutators and needs no time integration. Include the
model construction and Julia compilation costs when timing the first
gate. Time subsequent calls separately to estimate the cost of a sweep.

## What the order counts

`van_vleck` counts powers of inverse angular frequency. `floquet_magnus`
counts terms of the Magnus generator. Their leading averages are
orders zero and one respectively. For van Vleck, the derivative in

$$
P^\dagger H P-i\hbar P^\dagger\dot P
$$

brings down one power of $\omega$. To remove the oscillating part
through order $k$, SQT therefore calculates the kick through $k+1$.
Each step takes the mean as the next contribution to $H_{\rm eff}$
and integrates the nonzero harmonics to find the next kick. The
derivative includes commutators between $K$ and its time derivative.

Here `order` can be 0, 1 or 2 and defaults to 2. Use `hbar` for other
units. Use a positive period and a Hermitian drive with a finite set of
integer harmonics. The approximation works best when the couplings and
splittings in the chosen frame are small compared with $\hbar\omega$.
Near a resonance, first consider a [rotating frame](rotating.md).
For a finite Gaussian envelope, use [pulse integrals](representations.md#Reuse-a-smooth-pulse-across-amplitudes).

For the high-frequency expansion and its phase convention, see
[Eckardt and Anisimovas, sections 4.1–4.3](https://arxiv.org/pdf/1502.06477).
