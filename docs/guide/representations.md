# Basis changes and operator matrices

[Documentation home](../README.md)

Declare two bases on the same Hilbert space and give the cross-basis overlaps in one direction. The reverse overlap follows by conjugation. A complete change of basis requires exact overlaps that form a unitary matrix and agree with the known operator actions.

```julia
using SymbolicQuantumTheory
using Symbolics: Symbolics

H = HilbertSpace(:qubit; dimension=2)
@algebra Qubit H begin
    @operator X Z
    @basis z(n ∈ 0:1) begin
        @eigen Z => 1 - 2n
        @action X => z(1 - n)
    end
    @basis x(n ∈ 0:1) begin
        @eigen X => 1 - 2n
        @action Z => x(1 - n)
    end
    @overlaps z x sqrt(1 // 2) * [1 1; 1 -1]
end
```

## Convert coordinates

`basis_change(target, source)` puts target labels along the rows and source labels along the columns. The element in row `i`, column `j` is the overlap of the target bra at `i` with the source ket at `j`. Left multiplication by this matrix converts a column of source coordinates to target coordinates. `change_basis` applies that conversion directly. The checks use `Symbolics.simplify` to compare exact expressions containing square roots.

```julia
U = basis_change(Qubit.z, Qubit.x)
in_x = [0, 1]
in_z = change_basis(in_x, Qubit.z, Qubit.x)
@assert all(iszero, Symbolics.simplify.(in_z .- U * in_x))
@assert all(iszero, Symbolics.simplify.(change_basis(in_z, Qubit.x, Qubit.z) .- in_x))
```

## Represent an operator

`operator_matrix(A, target, source)` uses the same row and column convention, with `A` between the target bra and source ket. The two-argument form uses the same family on both sides. The result is an ordinary Julia matrix.

```julia
Z_in_z = operator_matrix(Qubit.Z, Qubit.z)
Z_in_x = operator_matrix(Qubit.Z, Qubit.x)
Z_from_x_to_z = operator_matrix(Qubit.Z, Qubit.z, Qubit.x)

@assert Z_in_z == [1 0; 0 -1]
@assert all(iszero, Symbolics.simplify.(Z_from_x_to_z - Z_in_z * U))
@assert all(iszero, Symbolics.simplify.(Z_from_x_to_z - U * Z_in_x))
```

For independent systems, pass the basis families in an explicit factor order. The final factor varies fastest in the matrix index.

```julia
q1, q2 = Qubit(:q1), Qubit(:q2)
joint = q1.X * q2.Z
in_order = operator_matrix(joint, (q1.z, q2.z))
swapped = operator_matrix(joint, (q2.z, q1.z))
permutation = [1, 3, 2, 4]
@assert swapped == in_order[permutation, permutation]

selected = operator_matrix(joint, (q1.z, q2.z); labels=(0:1, 0:0))
@assert selected == in_order[[1, 3], [1, 3]]
```

## Select a finite projection

For a restricted calculation, pass `labels` to select the same labels on both sides, or `rows` and `cols` for separate selections. An integer charge basis requires a finite selection to obtain a finite matrix. In that basis, the shift takes the highest retained state out of the cutoff. Matrix multiplication of two truncated shifts inserts a projection between the shifts.

```julia
@algebra Charge begin
    @unitary S
    @basis charge(n ∈ ℤ) begin
        @action S => charge(n + 1)
    end
end

labels = -2:2
T = operator_matrix(Charge.S, Charge.charge; labels)
whole_product = operator_matrix(Charge.S' * Charge.S, Charge.charge; labels)

@assert whole_product[end, end] == 1
@assert iszero((T' * T)[end, end])
```

- [Complex basis change](../../examples/basis_change.ipynb) checks conjugate overlaps and a round trip.
- [Operator matrices](../../examples/operator_matrices.ipynb) compares representations and exchanges the order of two factors.
- [Charge cutoff](../../examples/charge_cutoff.ipynb) constructs a finite Hamiltonian and checks its eigenpair within the selected model.

Next, inspect expressions with [diagrams](diagrams.md).
