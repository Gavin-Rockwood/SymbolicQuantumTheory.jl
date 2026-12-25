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

## Reuse a numerical operator

Suppose you have already chosen a basis and want to sweep the coupling
$g$ in $H(g) = g X_1 Z_2$. The two small matrices stay fixed for the
whole sweep. Give `compile` the system order and a dictionary mapping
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
coupling = compile(g * joint, (q1, q2), local_matrices; free_parameters=(g,))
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
pulse = compile(detuning * q1.Z + g * joint, (q1, q2), pulse_matrices;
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
angular_pulse = compile((detuning + g) * joint + detuning * q1.Z,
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

### Check the joint dimension before compiling

Three oscillators with ten levels each give a joint dimension of
$10^3 = 1000$. Adding a two-level spectator doubles it, even when the
Hamiltonian acts only on the oscillators. By default, `compile` accepts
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
drive = compile(0.5 * q1.Z + g * joint, (q1, q2), bindings)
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
projected_factors = compile(shift_product, Charge, Dict(Charge.S => T))
projected_product = compile(shift_product, Charge,
                            Dict(Charge.S => T, shift_product => whole_product))
@assert projected_factors() == T' * T # hide
@assert projected_product() == whole_product # hide
(projected_product()[end, end], projected_factors()[end, end])
```
