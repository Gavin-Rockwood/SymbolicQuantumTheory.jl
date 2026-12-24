# Quantum expressions and algebras

What happens when you add one unit of charge? Declare the rule once, then apply it to any integer charge state. A ket $|n\rangle$ represents charge $n$. The number operator $\hat N$ returns $n|n\rangle$, while the shift $\hat S$ returns $|n+1\rangle$.

## Declare an algebra

`@algebra` binds operators, state families and rules to a system. An `@eigen` rule gives the scalar multiplying the original state. An `@action` rule gives the whole result. Here `ℤ` allows every integer as a state label.

```@example guide-quantum
using SymbolicQuantumTheory

@algebra Charge begin
    @operator N :hermitian
    @operator S :unitary
    @derived jump = (S + S') / 2
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end

shifted = simplify(Charge.S * Charge.charge(2))
@assert shifted == Charge.charge(3) # hide
shifted
```

`Charge.S * Charge.charge(2)` constructs a `QExpr`, which represents a quantum expression with its written factors and system. `simplify` uses the declared action to produce the ket at charge three. In an operator product, the rightmost operator acts first.

The declaration gives you a single `QAlgebra` instance named `Charge`. Its operators and families belong to that instance. Use `Charge.space` for the underlying Hilbert space and `Charge.core` for its map rules. To make another copy of the system, call `Charge(:island)`. The [systems guide](systems.md) shows how those names distinguish two copies in a single calculation.

This declaration uses `CanonicalQuantumMechanics`, the default formalism. To make the choice explicit, put `@formalism CanonicalQuantumMechanics` at the start of the block or use the header `@algebra Charge{CanonicalQuantumMechanics} begin`. Choose one spelling per declaration.

The `:hermitian` property makes `Charge.N'` equal to `Charge.N`. The `:unitary` property makes `Charge.S'` the inverse shift. Both properties can appear on one declaration, as in `@operator X :unitary :hermitian` for a Pauli operator. Earlier examples may use the equivalent `@unitary` and `@hermitian` declaration forms.

For a standalone self-adjoint operator on an existing space, use `observable(:A, Charge.space)`. Give an operator a place in the algebra when you want to declare its actions or products alongside it.

## Read the action and the overlap

Julia writes the adjoint as `'`. Applied to a ket it gives a bra. A bra followed by a ket gives an overlap, and a ket followed by a bra gives an outer product. For instance, `Charge.charge(2) * Charge.charge(2)'` projects onto charge two.

The derived operator `Charge.jump` denotes the average of the two shifts. Predict its matrix element from charge two to charge three. Only the upward shift contributes, with weight $1/2$.

```@example guide-quantum
amplitude = simplify(Charge.charge(3)' * Charge.jump * Charge.charge(2))
@assert amplitude == 1 // 2 # hide
@assert simplify(Charge.S' * Charge.charge(2)) == Charge.charge(1) # hide
amplitude
```

## Supply an overlap as a local equation

A ket declared by name can stand for a state whose coordinates are unknown. If you know one of its overlaps, supply that equation to the calculation that needs it.

```@example guide-quantum
trial = ket(:trial, Charge.space)
overlap = trial' * Charge.charge(0)
facts = Relations(equations=(Equation(overlap, QExpr(1 // 3)),))
resolved = simplify(overlap, facts)
@assert resolved == 1 // 3 # hide
(; unresolved=simplify(overlap), resolved)
```

The equation belongs to `facts`. Pass it each time you want to use that evidence. For rules that carry assumptions such as a nonzero denominator, unresolved conditions stay attached to the result.

## Follow an adjoint through a sum

The jump from charge two produces equal contributions at charges three and one. Taking the adjoint of this sum turns each ket into a bra and conjugates the coefficient. The coefficient $1/2$ is real, so its value stays the same.

```@example guide-quantum
ψ = simplify(Charge.jump * Charge.charge(2))
@assert simplify(ψ' * Charge.charge(3)) == 1 // 2 # hide
ψ'
```

Set `auto=false` to keep the dagger around the whole expression.

```@example guide-quantum
adjoint(ψ; auto=false)
```

For a product the adjoint also reverses the order of the factors. These automatic steps require compatible domains. See [restricted adjoints](../core/adjoints.md) for the mathematical condition.

## Parameterize an operator

Use `@operator F(s)` when each argument selects an operator on the same system. Parameterized product rules use the arguments as pattern variables. An `@identity` declaration gives two expressions the same meaning.

```@example guide-quantum
@algebra Translation begin
    @operator T(n) :unitary
    @adjoints T(n) => T(-n)
    @identity T(0) == I
    @products begin
        T(n) * T(m) => T(n + m)
    end
end

translation = simplify(Translation.T(2) * Translation.T(3))
@assert translation == Translation.T(5) # hide
translation
```

Try replacing the second argument by $-2$. The product now translates by zero, so the identity rule applies. See [displacing a coherent state](../examples/displacement.md) for a product whose phase also depends on the order of the arguments.

```@raw html
<a id="Choose-a-state-family"></a>
<a id="Independent-systems-and-generated-maps"></a>
```

Next, [choose a state family](states.md) or [combine independent systems](systems.md).
