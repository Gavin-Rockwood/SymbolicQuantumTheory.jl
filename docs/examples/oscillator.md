# What happens when a ladder operator reaches the vacuum?

The occupation number $n$ counts the excitations of a harmonic oscillator. Removing a single excitation from $|1\rangle$ gives $|0\rangle$. What could removing one more possibly mean?

## Describe the two steps

The lowering operator $\hat a$ and its adjoint, the raising operator $\hat a^\dagger$, have the actions

$$
\hat a|n\rangle=\sqrt n\,|n-1\rangle,\qquad
\hat a^\dagger|n\rangle=\sqrt{n+1}\,|n+1\rangle.
$$

The allowed labels `ℕ₀` start at zero. In the following declaration, `create` names the adjoint. Read the product from right to left. Applying $\hat a^\dagger$ to $|3\rangle$ should give $2|4\rangle$.

```@example oscillator
using SymbolicQuantumTheory

@algebra Oscillator begin
    @operator N a create
    @adjoints begin
        a => create
    end
    @basis number(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * number(n - 1)
        @action create => sqrt(n + 1) * number(n + 1)
    end
end

let
    @assert simplify(Oscillator.a') == Oscillator.create # hide
    @assert simplify(Oscillator.N * Oscillator.number(3)) == 3 * Oscillator.number(3) # hide
    @assert simplify(Oscillator.a' * Oscillator.number(3)) == 2 * Oscillator.number(4) # hide

    simplify(Oscillator.a' * Oscillator.number(3))
end
```

The factor two is a ladder amplitude. It need not have magnitude one because the raising operator does not preserve lengths.

## Lower the vacuum

The coefficient $\sqrt n$ becomes zero at the bottom of the ladder. That zero makes the entire result vanish before we need a state with label $-1$.

```@example oscillator
let
    vacuum = Oscillator.number(0)
    vacuum_result = simplify(Oscillator.a * vacuum)
    @assert quantum_role(vacuum_result) === :ket # hide
    @assert ket_vector(vacuum_result) == zero(codomain(generate_map(vacuum))) # hide

    vacuum_result
end
```

The vacuum $|0\rangle$ is a physical state of unit length. The **zero ket** has length zero. Keeping the two separate is essential when following a sequence of operations.

## Does the order matter?

Start at $|2\rangle$. Raising and then lowering gives two factors of $\sqrt3$. In the other order both factors are $\sqrt2$. The bra on the left lets us compare the two amplitudes as numbers.

```@example oscillator
let
    state = Oscillator.number(2)
    lower_after_raise = simplify(state' * Oscillator.a * Oscillator.a' * state)
    raise_after_lower = simplify(state' * Oscillator.a' * Oscillator.a * state)
    @assert isequal(lower_after_raise, 3) # hide
    @assert isequal(raise_after_lower, 2) # hide

    lower_after_raise - raise_after_lower
end
```

The difference is one. At the vacuum the first path gives one and the second gives zero, so the difference stays one. In general the two paths give $n+1$ and $n$. This explains the commutator $[\hat a,\hat a^\dagger]=\hat I$ on the span of the number states.

## Derive the number operator

The second path also explains why $\hat N=\hat a^\dagger\hat a$. We can use that product directly in the declaration and write the adjoint action with a prime.

```@example oscillator
@algebra DerivedBoson begin
    @operator a
    @derived N = a' * a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * fock(n - 1)
        @action a' => sqrt(n + 1) * fock(n + 1)
    end
end

let
    @assert simplify(DerivedBoson.a' * DerivedBoson.fock(3)) == 2 * DerivedBoson.fock(4) # hide
    @assert ket_vector(simplify(DerivedBoson.a * DerivedBoson.fock(0))) == zero(DerivedBoson.space) # hide
    @assert simplify(DerivedBoson.N * DerivedBoson.fock(3)) == simplify(DerivedBoson.a' * DerivedBoson.a * DerivedBoson.fock(3)) == 3 * DerivedBoson.fock(3) # hide

    simplify(DerivedBoson.N * DerivedBoson.fock(3))
end
```

The two declarations agree on the states we tried. Both describe the ladder through its action on number states without imposing a highest occupied level. A finite matrix can introduce just such a boundary. See the [charge cutoff example](charge-cutoff.md) for what can go wrong.
