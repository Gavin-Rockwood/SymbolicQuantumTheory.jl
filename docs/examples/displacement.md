# How does displacement change a coherent state?

Displacing an oscillator vacuum prepares a coherent state. A second displacement adds to its amplitude and can also add a phase. Follow both changes using a family of operators indexed by a complex amplitude.

## Identify the two vacua

Write $|n\rangle$ for a Fock state with occupation $n$, and $|\beta\rangle$ for the normalized eigenket of $\hat a$ with eigenvalue $\beta$. Their zero-labelled states agree. The `@identity` declaration records that shared vacuum explicitly, so the displacement action on a coherent ket can also start at the Fock vacuum.

```@example example-displacement
using SymbolicQuantumTheory
using Symbolics: Num, @variables

@algebra Boson begin
    @operator a
    @operator D(α) :unitary
    @adjoints D(α) => D(-α)
    @derived N = a' * a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * fock(n - 1)
        @action a' => sqrt(n + 1) * fock(n + 1)
    end
    @eigenfamily coherent(β ∈ ℂ) begin
        @normalized
        @eigen a => β
        @action D(α) => exp((α * conj(β) - conj(α) * β) * (1 // 2)) * coherent(α + β)
    end
    @identity coherent(0) == fock(0)
    @identity D(0) == I
    @products begin
        D(α) * D(β) => exp((α * conj(β) - conj(α) * β) * (1 // 2)) * D(α + β)
    end
end

@variables α::Complex
prepared = simplify(Boson.D(α) * Boson.fock(0))
@assert prepared == Boson.coherent(α) # hide
@assert simplify(Boson.a * Boson.coherent(1 + im)) == (1 + im) * Boson.coherent(1 + im) # hide
@assert ket_vector(simplify(Boson.N * Boson.coherent(0))) == zero(Boson.space) # hide
prepared
```

The output is the coherent ket labelled by $\alpha$. The identity gives the action on the shared vacuum in either family. Further overlaps between Fock and coherent states would require additional rules.

## Add a second displacement

Apply $\hat D(i)$ to prepare $|i\rangle$, then apply $\hat D(1)$. The amplitude becomes $1+i$. The phase exponent is $(1\cdot(-i)-1\cdot i)/2=-i$. The rule for the operator product gives the same phase.

```@example example-displacement
displaced = simplify(Boson.D(1) * Boson.coherent(im))
phase = cos(Num(1)) - im * sin(Num(1))
@assert displaced == phase * Boson.coherent(1 + im) # hide
@assert simplify(Boson.D(1) * Boson.D(im)) == phase * Boson.D(1 + im) # hide
displaced
```

Reverse the order and predict the result. The sum of amplitudes stays $1+i$, while the sign of the exponent reverses, giving the conjugate phase.

```@example example-displacement
reversed = simplify(Boson.D(im) * Boson.coherent(1))
@assert reversed == conj(phase) * Boson.coherent(1 + im) # hide
reversed
```

See [bases and eigenfamilies](../guide/states.md) for what each family declares, and [parameterized operators](../guide/quantum.md#Parameterize-an-operator) for the product rule syntax.
