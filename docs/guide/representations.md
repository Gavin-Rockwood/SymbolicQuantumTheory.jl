# Basis changes and operator matrices

How do the same states and operators look in two coordinate systems? Use overlaps to convert the state coordinates, then follow the same rule for matrix elements.

Declare two bases on the same Hilbert space and give the cross-basis overlaps in one direction. The reverse overlap follows by conjugation. A complete change of basis requires exact overlaps that form a unitary matrix and agree with the known operator actions.

```@example guide-representations
using SymbolicQuantumTheory
using Symbolics: Symbolics

H = HilbertSpace(:qubit; dimension=2)
@algebra Qubit H begin
    @operator X :unitary :hermitian
    @operator Z :unitary :hermitian
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
        @action X => z(1 - n)
    end
    @basis x(n ∈ 0:1) begin
        @eigen X => 1 - 2n
        @action Z => x(1 - n)
    end
    @overlaps z x sqrt(1 // 2) * [1 1; 1 -1]
end;
```

## Convert coordinates

To inspect just the overlaps, use `overlap_matrix(Qubit.z, Qubit.x)`. Its first column contains the two amplitudes of the first $x$ state in the $z$ basis. A complete basis change additionally checks that the two coordinate systems are compatible. To add overlap data to an existing algebra, `with_overlaps` returns a new instance with those rules.

`basis_change(target, source)` puts target labels along the rows and source labels along the columns. The element in row `i`, column `j` is the overlap of the target bra at `i` with the source ket at `j`. Left multiplication by this matrix converts a column of source coordinates to target coordinates. `change_basis` applies that conversion directly. The checks use `Symbolics.simplify` to compare exact expressions containing square roots.

```@example guide-representations
U = basis_change(Qubit.z, Qubit.x)
in_x = [0, 1]
in_z = change_basis(in_x, Qubit.z, Qubit.x)
@assert all(iszero, Symbolics.simplify.(in_z .- U * in_x)) # hide
@assert all(iszero, Symbolics.simplify.(change_basis(in_z, Qubit.x, Qubit.z) .- in_x)) # hide
in_z
```

## Convert from numerical assignments

Use `to_numeric` when you already have matrices or state vectors for the
symbolic operators and kets in your model. You can reuse a single
`assignments` dictionary across a Hamiltonian and a state. Supply
`value_assignment` separately to fix scalar coefficients.

```@example guide-representations
Symbolics.@variables gap
assignments = Dict(Qubit.X => [0 1; 1 0], Qubit.Z => [1 0; 0 -1],
                   Qubit.z(0) => [1, 0])
value_assignment = Dict(gap => 2)
numeric_H = to_numeric(Qubit.X + gap * Qubit.Z, assignments, value_assignment)
numeric_ψ = to_numeric(Qubit.z(0), assignments, value_assignment)
@assert numeric_H == [2 1; 1 -2] && numeric_ψ == [1, 0] # hide
(; numeric_H, numeric_ψ)
```

For kets, `states` can generate a numerical basis ket from its labels
when there is no explicit assignment. Map each bound basis family to its
own callable, or supply one callable when the same convention applies to
every basis family in the state. The callable receives the labels as
positional arguments and runs only for basis kets needed by the expression.

```@example guide-representations
z_state = n -> n == 0 ? [1, 0] : [0, 1]
superposition = (Qubit.z(0) + Qubit.z(1)) / 2
generated = to_numeric(superposition; states=Dict(Qubit.z => z_state))
@assert generated == [1//2, 1//2] # hide
generated
```

For composite expressions, set `spaces=(left, right)` to choose the tensor
order. The rightmost system varies fastest. A full-support joint ket binding
can establish this order for both the operator and ket conversion.

### Enumerate ket coordinates

Pass an orthonormal basis family or an ordered tuple of families as `states`
and select finite `labels` to obtain ket coordinates without supplying
vectors. In a Cartesian selection, each axis belongs to one family. A
multi-index label such as `(1, -1)` is one entry on its axis, and a named
label such as `:ready` works the same way. The last axis varies fastest.
If you also supply `spaces`, use the same order as `states`.

In this example the spin axis lists two `(j, m)` labels and the readout
axis lists two symbols. The amplitude of `spin.jm(1, 1)` lies outside the
selection, so its scalar value is unnecessary for this projection.

```@example guide-representations
@algebra ReadoutSpin begin
    @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
end
@algebra ReadoutTag begin
    @basis tagged(label ∈ (:ready, :done)) begin end
end

spin, tag = ReadoutSpin(:spin), ReadoutTag(:tag)
families = (spin.jm, tag.tagged)
ket_labels = ([(0, 0), (1, -1)], [:ready, :done])
Symbolics.@variables outside
spin_readout = spin.jm(0, 0) * tag.tagged(:ready) +
               gap * spin.jm(1, -1) * tag.tagged(:done) +
               outside * spin.jm(1, 1) * tag.tagged(:done)

coordinates = to_numeric(spin_readout, Dict(), value_assignment; states=families, labels=ket_labels)
@assert coordinates == [1, 0, 0, 2] # hide
coordinates
```

Each Cartesian axis uses a lookup from the full local label to its
one-hot coordinate in that axis. These lookups place each retained
amplitude directly in its joint coordinate. For an arbitrary joint
order, list the complete joint labels explicitly.

```@example guide-representations
joint_labels = [((1, -1), :done), ((0, 0), :ready)]
selected_coordinates = to_numeric(spin_readout, Dict(), value_assignment;
                                  states=families, labels=joint_labels)
@assert selected_coordinates == [2, 1] # hide
selected_coordinates
```

A binding for the whole ket takes precedence. Within an expanded state,
an explicit joint ket binding takes precedence over its local bindings.
Local assignments override the corresponding coordinate lookups or
generators. For Cartesian layouts, use the selected axis lengths as the
dimensions of local vectors. For arbitrary joint lists, supply whole
joint ket bindings as raw vectors in the listed coordinate order.

```@example guide-representations
spin_override = Dict(spin.jm(1, -1) => [1, 0])
overridden = to_numeric(spin_readout, spin_override, value_assignment;
                        states=families, labels=ket_labels)
@assert overridden == [1, 2, 0, 0] # hide
overridden
```

### Reuse a numerical evaluator

For a single conversion, `to_numeric` prepares and evaluates the
expression with the supplied values. Use `prepare_numeric` to create a
callable `NumericalEvaluator` for repeated evaluation. The evaluator
reuses the chosen layout and numerical bindings.
It prepares shared scalar subexpressions once and evaluates them in
shared slots for each parameter point before assembling the matrix or
vector. A ket generator runs during preparation for potentially active
local basis kets, whose numerical vectors are reused on later calls.

You can prepare the evaluator before choosing scalar values. Pass an
optional `value_assignment` to set defaults, then call `evaluator()` to
evaluate at those defaults. To vary a
parameter, pass a dictionary keyed by its Symbolics variable or
unambiguous full name as a symbol or string. Each call starts from the
original defaults, and unrelated keys are ignored. Use `missing` to clear
a default when the representation supports an unresolved value.

```@example guide-representations
evaluate_state = prepare_numeric(spin_readout, Dict(), value_assignment;
                                 states=families, labels=ket_labels)
reference_state = evaluate_state()

current_state = evaluate_state(Dict(:gap => 0.75f0))
@assert evaluate_state() == reference_state == [1, 0, 0, 2] # hide
@assert current_state == Float32[1, 0, 0, 0.75] # hide
current_state
```

The same function prepares an operator from its assigned matrices. Here
the parameter values are supplied on the first call.

```@example guide-representations
evaluate_H = prepare_numeric(Qubit.X + gap * Qubit.Z, assignments)
reference_H = evaluate_H(value_assignment)
updated_H = evaluate_H(Dict(gap => -1))
@assert reference_H == numeric_H # hide
@assert updated_H == [-1 1; 1 1] # hide
updated_H
```

Resolve symbolic basis labels before preparing a ket. Later calls vary
scalar amplitudes within the fixed layout. If a scalar expression is
unsupported by the prepared path, use one-shot
`to_numeric` for forms that it supports.

With QuantumToolbox inputs, fixed expressions return an operator or ket.
An operator with unfixed scalar coefficients multiplying fixed matrices
returns a `QuantumToolbox.QobjEvo`.
Pass `time=t` to let the solver supply the value of the symbolic time
variable. Supply the other free values in the solver's parameter dictionary
`p`, keyed by their Symbolics variables so each callback reads `p[var]`.
For a prepared operator, the evaluator's overrides fix scalar values
before it returns the operator or evolution object. Leave the `time`
variable unassigned so the solver can supply it.

## Represent an operator

`operator_matrix(A, target, source)` uses the same row and column convention, with `A` between the target bra and source ket. The two-argument form uses the same family on both sides. The result is an ordinary Julia matrix.

```@example guide-representations
Z_in_z = operator_matrix(Qubit.Z, Qubit.z)
Z_in_x = operator_matrix(Qubit.Z, Qubit.x)
Z_from_x_to_z = operator_matrix(Qubit.Z, Qubit.z, Qubit.x)

@assert Z_in_z == [1 0; 0 -1] # hide
@assert all(iszero, Symbolics.simplify.(Z_from_x_to_z - Z_in_z * U)) # hide
@assert all(iszero, Symbolics.simplify.(Z_from_x_to_z - U * Z_in_x)) # hide
Z_in_x
```

In the $z$ basis the spin operator is diagonal. In the $x$ basis it exchanges the two basis states, which puts the ones off the diagonal.

For independent systems, pass the basis families in an explicit factor order. The final factor varies fastest in the matrix index.

```@example guide-representations
q1, q2 = Qubit(:q1), Qubit(:q2)
joint = q1.X * q2.Z
in_order = operator_matrix(joint, (q1.z, q2.z))
swapped = operator_matrix(joint, (q2.z, q1.z))
permutation = [1, 3, 2, 4]
@assert swapped == in_order[permutation, permutation] # hide

selected = operator_matrix(joint, (q1.z, q2.z); labels=(0:1, 0:0))
@assert selected == in_order[[1, 3], [1, 3]] # hide
selected
```

## Select a finite projection

For a restricted calculation, pass `labels` to select the same labels on both sides, or `rows` and `cols` for separate selections. An integer charge basis requires a finite selection to obtain a finite matrix. In that basis, the shift takes the highest retained state out of the cutoff. Matrix multiplication of two truncated shifts inserts a projection between the shifts.

```@example guide-representations
@algebra Charge begin
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @action S => charge(n + 1)
    end
end

labels = -2:2
T = operator_matrix(Charge.S, Charge.charge; labels)
whole_product = operator_matrix(Charge.S' * Charge.S, Charge.charge; labels)

@assert whole_product[end, end] == 1 # hide
@assert iszero((T' * T)[end, end]) # hide
(whole_product[end, end], (T' * T)[end, end])
```

At the charge cutoff, the two entries above give `(1, 0)` because the intermediate shift leaves the retained space.

Predict what happens to charge two if the labels instead run from `-3:3`. Charge three is now available as an intermediate state, so inspect the second-to-last diagonal entry. Both calculations give one there. See [why a finite cutoff breaks the shift](../examples/charge-cutoff.md) for the operator calculation behind that difference.

### Select states with more than one label

In the [angular momentum basis](../examples/angular-momentum.md), $m$ depends on $j$. The selection `labels=(1:2, -1:1)` requests six states, with $m$ varying fastest. All are valid. Changing the first range to `0:1` would also request $(0,-1)$ and $(0,1)$, which do not exist.

For an irregular selection, list complete labels instead. For example, `labels=[(0, 0), (1, -1), (1, 1)]` requests three states in that order. The diagonal of $\hat J_z$ in this selection is $0,-\hbar,+\hbar$.

The [lattice hopping example](../examples/lattice-hopping.md#Follow-one-hop) uses the same tuple selection for occupation states in a many-body basis.

## Reuse a matrix compilation plan

The advanced examples below use the internal matrix compilation engine,
`SymbolicQuantumTheory.compile`, to inspect compiled terms, choose positional
inputs, or write results into a destination matrix. For dictionary-based
parameter sweeps, use the [numerical evaluator](#Reuse-a-numerical-evaluator).

Suppose you have already chosen a basis and want to sweep the coupling
$g$ in $H(g) = g X_1 Z_2$. The two small matrices stay fixed for the
whole sweep. Give the compiler the system order and a dictionary mapping
each local operator to its matrix. You can use matrices from
`operator_matrix` or supply your own.

With `(q1, q2)`, the first qubit varies slowest. The compiler places
$X_1$ on the first factor and $Z_2$ on the second, so the matrix for
$H(g)$ is $g(X \otimes Z)$. Swapping the order changes the matrix to
$g(Z \otimes X)$. Both choices describe the same coupling.

Use `free_parameters=(g,)` to choose the positional argument of the
resulting function. For several parameters, the tuple gives the order
in which to supply their values. You can also call the function with a
dictionary keyed by the symbolic parameters. Compile again if you
change the local matrices or the order of the systems.

```@example guide-representations
Symbolics.@variables g
local_matrices = Dict(q1.X => operator_matrix(q1.X, q1.z),
                      q2.Z => operator_matrix(q2.Z, q2.z))
coupling = SymbolicQuantumTheory.compile(g * joint, (q1, q2), local_matrices; free_parameters=(g,))
@assert coupling(2) == 2 * in_order # hide
@assert coupling(Dict(g => -1)) == -in_order # hide
coupling(2)
```

### Choose the inputs to vary

Suppose the detuning is known and the coupling changes during a pulse.
Supply the detuning in the `parameters` dictionary. The compiler uses
that value once to form the constant part of the matrix. You can now
try several couplings without rebuilding the operator.

| How you specify the inputs | What the callable expects |
| --- | --- |
| Only `parameters` | Every omitted variable and every entry marked `missing`, in name order |
| `free_parameters=(g,)` | A new value of `g`, even if the dictionary has a reference value for it |
| `free_parameters=()` | No arguments. Every variable requires a fixed value at compilation |

When you choose the free inputs explicitly, the compiler checks that
every other variable has a value. Inspect `plan.parameters` for the
argument order and `plan.keys` for the corresponding dictionary keys.
You may select a variable by its exact name. Choosing `"g"` means
that the dictionary must use the string `"g"` too. For a waveform,
pass a dictionary and the time to
`plan(p, t)`. Each entry can be a number or a function of time.
Use `auto_time_dependence=false` to require numeric entries.

If a solver takes a fixed matrix and a list of driven terms, use
`compiled_terms(plan)`. Each pair contains a fixed matrix and a
function of the parameters and time. The solver can reuse those
matrices throughout the pulse. A parameter inside a matrix exponential
generally prevents this separation. Evaluate that plan directly.

```@example guide-representations
Symbolics.@variables detuning
pulse_matrices = merge(local_matrices, Dict(q1.Z => operator_matrix(q1.Z, q1.z)))
pulse = SymbolicQuantumTheory.compile(detuning * q1.Z + g * joint, (q1, q2), pulse_matrices;
                parameters=Dict(detuning => 1 // 2), free_parameters=("g",))
pulse_values = Dict("g" => t -> t^2)
pulse_time = 1 // 2
parts = compiled_terms(pulse)
response = parts.constant + sum(coefficient(pulse_values, pulse_time) * matrix
                                for (matrix, coefficient) in parts.terms)
@assert pulse(pulse_values, pulse_time) == response # hide
@assert response == (1 // 2) * operator_matrix(q1.Z, (q1.z, q2.z)) + (1 // 4) * in_order # hide
response
```

Compilation preserves your units. If the input is $H/h$ in cycles per
nanosecond, `scalar=2π` gives $H/\hbar$ in radians per nanosecond.
Use `energy_shift` to subtract a multiple of the identity before
scaling. Both settings apply once, including when you request the
separate matrices.

Use `evaluate!` to reuse a destination matrix across pulse samples.
In the following example, both terms contain the same fixed detuning.
The compiler combines their fixed contributions into
$2\pi\,\mathrm{detuning}\,(X_1 Z_2 + Z_1)$ and stores the driven
matrix $2\pi X_1 Z_2$. Each call overwrites the destination with the
constant matrix plus the driven contribution at the requested time.

```@example guide-representations
angular_pulse = SymbolicQuantumTheory.compile((detuning + g) * joint + detuning * q1.Z,
                        (q1, q2), pulse_matrices; parameters=Dict(detuning => 1 // 2),
                        free_parameters=("g",), scalar=2π)
angular_parts = compiled_terms(angular_pulse)
destination = similar(angular_parts.constant)
@assert angular_parts.constant ≈ π * (in_order + operator_matrix(q1.Z, (q1.z, q2.z))) # hide
for time in (1 // 2, 3 // 4)
    evaluate!(destination, angular_pulse, pulse_values, time)
    @assert destination ≈ angular_pulse(pulse_values, time) # hide
end
destination
```

Choose a destination that can hold every sample. Here all coefficients
and matrix entries are real. If the drive can introduce complex entries,
use a complex buffer even when the constant matrix is real. Copy the
result to keep a particular sample before overwriting the buffer.
Matrix functions such as a time-dependent exponential can still
allocate intermediate matrices.

### Integrate a ramp with a carrier

Suppose the drive amplitude grows linearly, so that $H(t)=t\cos(\nu t)X$
in angular-frequency units. The operator stays fixed. To find the first
Magnus term we need the signed area of the waveform, multiplied by
$-iX$. Start with the area alone.

```@example guide-representations
Symbolics.@variables τ ν duration
area = integral(τ * cos(ν * τ), τ, (0, duration))
@assert evaluate_integrals(area) == area # hide
area
```

Why does the integral stay in place? At $\nu=0$ the carrier is constant.
Substitute zero first and the area is just $T^2/2$.

```@example guide-representations
dc = evaluate_integrals(substitute(area, ν => 0))
@assert iszero(Symbolics.simplify(dc - duration^2 / 2)) # hide
QExpr(dc)
```

When you know the carrier frequency is nonzero, supply that fact.
Integration by parts gives

$$
\int_0^T t\cos(\nu t)\,dt
=\frac{T\sin(\nu T)}{\nu}+\frac{\cos(\nu T)-1}{\nu^2}.
$$

```@example guide-representations
nonzero = Relations(assumptions=(Assumption(ν, Nonzero()),))
moment = evaluate_integrals(area, nonzero)
@assert iszero(imag(moment)) # hide
QExpr(moment)
```

The same operation works on a driven operator. Compile the result once,
then change the frequency and duration. For a quarter cycle with
$\nu=2$ and $T=\pi/4$, the area is $\pi/8-1/4$.

```@example guide-representations
drive = integral(τ * cos(ν * τ) * Qubit.X, τ, (0, duration))
integrated = evaluate_integrals(drive, nonzero)
x = operator_matrix(Qubit.X, Qubit.z)
area_matrix = SymbolicQuantumTheory.compile(integrated, Qubit, Dict(Qubit.X => x);
                      free_parameters=(ν, duration))
@assert area_matrix(2, π/4) ≈ (π/8 - 1/4) * x # hide
area_matrix(2, π/4)
```

A product can contain a constant component even when each frequency is
nonzero. For example, $\cos^2(\nu t)=(1+\cos(2\nu t))/2$. The constant
contributes $T/2$. With two different carriers, their difference can
also vanish. SQT checks the resulting frequencies before dividing.
If a difference might be zero, keep the integral until you can
substitute the frequencies or supply the missing fact.

For sweeps that pass through resonance, keep the original held integral.
With floating-point inputs, `evaluate_integrals` warns and returns the
original expression if it detects a risk of cancellation. This check
runs during integration. Substituting a tiny frequency into an already
derived formula can still lose precision when $\cos(\nu T)$ rounds to
one. The next example shows how to request numerical integration.

### Reuse a smooth pulse across amplitudes

Suppose you know the shape of a pulse and want to tune its amplitude.
Write $H(t)=D+A f(t)X$, where $D$ and $X$ are fixed operators. The
waveform $f(t)$ can include a Gaussian envelope and a carrier with any
initial phase. Use angular frequencies and set $\hbar=1$.

For a gate running from $a$ to $b$, the second-order Magnus calculation
depends on just two numbers. One measures the signed pulse area. The
other measures how that area is distributed around the midpoint.

$$
M_0=\int_a^b f(t)\,dt,\qquad
M_1=\int_a^b \left(t-\frac{a+b}{2}\right)f(t)\,dt.
$$

The generator through second order is

$$
\Omega=-i(b-a)D-i A M_0 X+A M_1[D,X].
$$

The last term explains why two pulses with the same area can give
different gates. Moving the drive earlier or later changes how much
time the system evolves under the drift before and after the drive.
If $D$ commutes with $X$, this distinction vanishes.

To compile the calculation, build a held `propagator`, extract the
generator with `magnus(U; order=2, generator=true)` and use
`evaluate_integrals` for polynomials and their products with finite
harmonics. Gaussian envelopes stay inside held integrals. When some
integrals remain, load the optional solver and pass
`integrator=(; method=:adaptive)` to the compiler. The integration variable
stays inside the integral. The callable takes the free pulse parameters.

Here is a complete example for a pulse that lasts 1.25 carrier cycles.
Use a project with `SciMLBase` and `OrdinaryDiffEqTsit5` installed alongside
`SymbolicQuantumTheory` and `Symbolics`. Importing both solver packages
enables the optional integration extension.

```julia
using LinearAlgebra: I
using SymbolicQuantumTheory
using Symbolics: @variables
import SciMLBase, OrdinaryDiffEqTsit5

@variables t A
@algebra PulseQubit HilbertSpace(:pulse_qubit; dimension=2) begin
    @operator X :hermitian
    @operator Z :hermitian
end
mx, mz = [0 1; 1 0], [1 0; 0 -1]
operators = Dict(PulseQubit.X => mx, PulseQubit.Z => mz)

a, b = 0.37, 4.83
midpoint, σ = (a + b) / 2, (b - a) / 4
ω, ϕ = 2π * 1.25 / (b - a), 0.42
drift = 0.04
drive(time) = (exp(-((time - midpoint) / σ)^2 / 2) - exp(-2)) * cos(ω*time + ϕ)
H = drift * PulseQubit.Z + A * drive(t) * PulseQubit.X
U = propagator(H, (a, b); time=t, hbar=1);

Ω2 = evaluate_integrals(magnus(U; order=2, generator=true))
options = (; method=:adaptive, abstol=1e-11, reltol=1e-9,
           maxsteps=100_000, maxstates=4096)

gate = SymbolicQuantumTheory.compile(exp(Ω2), PulseQubit, operators;
    free_parameters=[A], storage=:dense, integrator=options);
gate(0.15)
```

With only $A$ free, the compiler integrates the fixed waveform during
setup. Each call assembles a matrix and, if you compiled `exp(Ω)`,
computes its exponential. Making the pulse width or duration a free
parameter can require new scalar integrals on each call. Use the whole
plan for that case so all matrix terms share the scalar calculation.
Use `compiled_terms` only when all integrals are fixed and the result
is a sum of fixed matrices times scalar coefficients.

The solver groups nested integrals with a common lower bound and the
preceding integration time as each inner upper bound. For example,
the derivative of the outer integral of $f(t)\int_a^t g(s)\,ds$
only needs the current value of the inner integral. The solver advances
both values together. If two terms need the same inner integral, they
share its current value. For example, a square of that integral takes
one running value and multiplies it by itself. This is how the
[Magnus recurrence](rotating.md#How-the-fourth-order-calculation-works)
uses products of lower-order terms. Supply known pulse edges as `breakpoints` in
the options so the solver visits them even for a very short segment.

Tightening the scalar solver tolerances checks the integrals. To check
the Magnus approximation itself, vary the expansion order or compare
with direct evolution for the same pulse. This distinction matters for
long pulses, even if the two moments are known to high precision.

### Check the joint dimension before compiling

Three oscillators with ten levels each give a joint dimension of
$10^3 = 1000$. Adding a two-level spectator doubles it, even when the
Hamiltonian acts only on the oscillators. By default, the compiler accepts
the first layout and rejects the second before copying the bindings or
building any joint matrices. To allow the larger layout deliberately,
pass `max_dims=2000`.

The default `max_dims=1000` limits the product of the local dimensions for
dense and sparse storage. For a memory estimate, a single dense
`ComplexF64` matrix at dimension 2000 takes about 64 MB. A driven model
can retain several such matrices.

### Choose storage for a sweep

With `storage=:auto`, supplying only sparse matrices gives a sparse plan.
A mix of dense and sparse matrices gives a dense plan. Set
`storage=:sparse` or `storage=:dense` to choose explicitly, and inspect
`plan.storage` to see the result.

During a pulse, a coupling may pass through zero and become nonzero
again. For a sparse sum of fixed operators, the compiler records all
positions that can contribute. Reuse a buffer from the first sample with
`evaluate!` to update the values at those positions. The buffer can
contain stored zeros when a drive is off.

Matrix functions such as `exp(g * q1.X)` can fill an entire matrix.
Choose `storage=:dense` for matrix `exp`, `sin` or `cos`. A scalar pulse
such as `sin(g) * q1.X` works with sparse storage.

The optional `herm_check` compares the trace norm of each matrix's
Hermiticity defect with a tolerance. The default of zero skips the check.
With a positive tolerance the compiler first tries inexpensive sparse
bounds. If they are inconclusive, it computes singular values on a dense
copy of the affected rows and columns. That can be the full matrix.

### Pass operators from QuantumToolbox

Load QuantumToolbox alongside SymbolicQuantumTheory to activate the
extension. Use the local operators directly in the dictionary. For
example, binding `q1.X` to `QT.sigmax()` lets the compiler place it on
the first qubit and include the identity on the second.

When any binding is a QuantumToolbox operator, the plan and
`compiled_terms` return operators with the subsystem dimensions in the
chosen order. A dictionary containing only Julia matrices still gives
Julia matrices. You can reuse a compatible operator as the destination
for `evaluate!`.

Here the drive changes the strength of $X_1 Z_2$ while a detuning
acts on the first qubit. You can sample the operator directly or pass
the same fixed operators and pulse callbacks to `QT.QobjEvo`.

```julia
import QuantumToolbox as QT

bindings = Dict(q1.X => QT.sigmax(), q1.Z => QT.sigmaz(), q2.Z => QT.sigmaz())
drive = SymbolicQuantumTheory.compile(0.5 * q1.Z + g * joint, (q1, q2), bindings)
envelope = Dict(g => t -> sin(t))
sample = drive(envelope, 0.25)

parts = compiled_terms(drive)
evolution = QT.QobjEvo((parts.constant, parts.terms...))
@assert evolution(envelope, 0.25) ≈ sample
```

For a driven QuantumToolbox plan, `compiled_terms` gives the solver
matrices with a common complex floating-point element type. This matters
even for real pulses. Expanding $(N-n_g I)^2$ produces a term $n_g^2 I$,
and an integer identity cannot store a fractional coefficient. You can
leave the identity out of the bindings. The compiler supplies it and
keeps sparse storage when the plan is sparse.

### Keep paths through discarded states

Return to the charge cutoff above. If you supply only `Charge.S => T`,
the compiler forms the product of the two finite matrices for
`Charge.S' * Charge.S`. To retain the path through charge three,
supply the complete product as well, using
`(Charge.S' * Charge.S) => whole_product`. This entry takes precedence
when the complete local product matches. It does not change the
matrix used for a single shift.

To discover products programmatically, use
[`operator_factors` on each expanded summand](rewriting.md#Inspect-one-product-before-projection).

```@example guide-representations
shift_product = Charge.S' * Charge.S
projected_factors = SymbolicQuantumTheory.compile(shift_product, Charge, Dict(Charge.S => T))
projected_product = SymbolicQuantumTheory.compile(shift_product, Charge,
                            Dict(Charge.S => T, shift_product => whole_product))
@assert projected_factors() == T' * T # hide
@assert projected_product() == whole_product # hide
(projected_product()[end, end], projected_factors()[end, end])
```
