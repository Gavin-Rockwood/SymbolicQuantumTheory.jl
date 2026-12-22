# How does a local operator act on two transmons?

Take two devices with charge labels two and three. We want to count the charge on the first device and later transfer one unit from the second to the first. Both devices obey the same rules. How will the calculation know which one to change?

## Give each device a name

For each device the charge operator $\hat N$ returns the charge label as its eigenvalue. The unitary shift $\hat S$ adds one charge. Its adjoint removes one. These are charge basis states of the device. A transmon Hamiltonian can mix them.

```@example transmons
using SymbolicQuantumTheory

@algebra Transmon begin
    @operator N
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end;
```

Calling `Transmon` twice gives two independent copies. The names `:q1` and `:q2` label the systems. A product of their kets describes a joint state.

Before running the next block, predict the result of multiplying the two charge operators. Each contributes its own eigenvalue, so the total factor should be $2\times3=6$.

```@example transmons
q1, q2 = Transmon(:q1), Transmon(:q2)
k1, k2 = q1.charge(2), q2.charge(3)
ψ = k1 * k2
coupling = simplify(q1.N * q2.N * ψ)

@assert coupling == simplify(q2.N * q1.N * ψ) == 6 * ψ # hide
@assert simplify((q1.N + 10 * q2.N) * ψ) == 32 * ψ # hide

coupling
```

The product alone cannot tell you which device carries which charge. Try `simplify((q1.N + 10 * q2.N) * ψ)`. The result is $2+10(3)=32$ times the state. Swapping the two labels would give $23$ instead.

## Count just the first charge

Acting with $\hat N_1$ on $|2\rangle_1|3\rangle_2$ multiplies the whole state by two. The second device keeps its charge. But `q1.N * k2` alone supplies no state for the first device, so Julia raises `DimensionMismatch`. The following block catches that error and then evaluates the complete expression.

```@example transmons
mismatch = try
    q1.N * k2
    nothing
catch error
    error
end
@assert mismatch isa DimensionMismatch # hide
@assert simplify(q1.N * (k2 * k1)) == simplify((q1.N * k1) * k2) == 2 * ψ # hide

simplify(q1.N * (k1 * k2))
```

The same local rule works if the two kets are written in the opposite order. The system labels determine the pairing between operators and states.

## Transfer one unit

The shift on the first device increases its charge. The adjoint shift on the second decreases its charge.

$$
\hat S_1\hat S_2^\dagger\,|2\rangle_1|3\rangle_2
=|3\rangle_1|2\rangle_2.
$$

```@example transmons
shifted = simplify(q1.S * q2.S' * ψ)
@assert shifted == q1.charge(3) * q2.charge(2) # hide
@assert simplify(q1.N * shifted) == 3 * shifted # hide

shifted
```

The total charge is still five. Measuring just the first charge now gives three. Try replacing the adjoint by `q2.S`. Both charges then increase, giving labels three and four.

The [systems guide](../guide/systems.md) shows how to inspect the joint map. To see why a finite matrix can lose a charge at its edge, follow the [cutoff example](charge-cutoff.md).
