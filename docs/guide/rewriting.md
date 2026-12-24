# Rewrite operator expressions

When you expand a polynomial of operators, the order of the factors matters. Start with a creation operator $\hat a^\dagger$ and an annihilation operator $\hat a$. Their commutator is $[\hat a,\hat a^\dagger]=1$.

```@example guide-rewriting
using SymbolicQuantumTheory
using Symbolics: @variables, Symbolics

@algebra Boson begin
    @operator a B
    @operator X :hermitian :unitary
    @derived N = a' * a
    @commutators begin
        [a, a'] => 1
    end
    @basis number(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * number(n - 1)
        @action a' => sqrt(n + 1) * number(n + 1)
    end
end;
```

`simplify`, `expand` and `substitute` share the `Symbolics` bindings. Those functions keep their scalar behavior and also dispatch on quantum expressions.

## Expand and factor

The two mixed terms in the square of $\hat a+\hat a^\dagger$ have opposite orders. `expand` distributes the product and keeps both terms.

```@example guide-rewriting
square = (Boson.a + Boson.a')^2
distributed = expand(square)
@assert length(terms(distributed)) == 4 # hide
@assert Boson.a * Boson.a' != Boson.a' * Boson.a # hide
distributed
```

`factor_left` and `factor_right` extract common factors on the indicated side when the rewrite preserves their domains. With the auxiliary operator $\hat B$, the first factor in both terms is $\hat a$.

```@example guide-rewriting
factored = factor_left(Boson.a^2 + Boson.a * Boson.B)
@assert factored == Boson.a * (Boson.a + Boson.B) # hide
factored
```

## Order with a commutator

To build the two possible combinations directly, use `commutator(A, B)` for $\hat A\hat B-\hat B\hat A$ and `anticommutator(A, B)` for $\hat A\hat B+\hat B\hat A$. The mixed terms in the square form an anticommutator. The commutator tells us how to reorder them.

Move creation operators to the left by passing the order to `order_operators`. Predict how the mixed terms combine. The swap $\hat a\hat a^\dagger=\hat a^\dagger\hat a+1$ supplies an identity term, and there are two copies of $\hat a^\dagger\hat a$ in the result.

```@example guide-rewriting
ordered = order_operators(distributed, (Boson.a', Boson.a))
@assert simplify(Boson.number(0)' * ordered * Boson.number(0)) == 1 # hide
ordered
```

Use `@order a' a` in the declaration if you want `simplify` to use that order by default. Exchanging operators requires a known law. Each resulting term can use the other applicable rules in that same call.

## Simplify beside a held function

A function of an operator can stay symbolic while other terms simplify. Here two applications of the Hermitian unitary `Boson.X` give the identity.

```@example guide-rewriting
held = cos(Boson.B)
reduced = simplify(held + Boson.X * Boson.X)
@assert reduced == held + operator(identitymap(Boson.space)) # hide
reduced
```

Use `simplify` for algebraic reductions and `expand` when you want individual summands. `max_steps` bounds accepted simplification steps. The `max_terms` option on `expand` bounds the resulting expansion.

## Substitute and select

`substitute(expr, old => new)` replaces an expression where it occurs in the written tree or as a contiguous sum or product. Replacing the number operator here changes the input polynomial. The substitution by itself does not assert an operator identity.

```@example guide-rewriting
changed = substitute(Boson.N + 2 * Boson.N, Boson.N => Boson.a + Boson.a')
@assert changed == Boson.a + Boson.a' + 2 * (Boson.a + Boson.a') # hide
changed
```

To replace an operator on a different system, use the desired instance explicitly. The new expression takes its support from the replacement and the untouched factors.

```@example guide-rewriting
left, right = Boson(:left), Boson(:right)
local_expr = left.N + 2left.B
moved = substitute(local_expr, left.N => right.N)
@assert moved == right.N + 2left.B # hide
@assert domain(moved) == Set((left.space, right.space)) # hide
moved
```

Here the number term moves to `right` and the second term still acts on `left`. In a product containing a state, the result must have compatible endpoints, so changing an operator's system may also require replacing the state.

## Keep or remove whole summands

Consider a sum containing a linear ladder term, a number term and a square. Predict which terms survive if you remove just the linear summand.

```@example guide-rewriting
H = Boson.a + 3Boson.N + Boson.a^2
without_linear = set_zero(H, Boson.a; exact=true)
number_term = keep_only(H, Boson.a' * (@...))
@assert without_linear == 3Boson.N + Boson.a^2 # hide
@assert number_term == 3Boson.N # hide
@assert coefficient(H, Boson.N) == 3 # hide
without_linear
```

The number operator survives because its whole ordered body is $\hat a^\dagger\hat a$. The wildcard `@...` in `keep_only` selects the term beginning with $\hat a^\dagger$, with its original coefficient. The default `set_zero` also finds a matching factor inside a larger product. Use `collect_coefficients` when repeated ordered words should be combined, for example to turn `2Boson.N + 3Boson.N` into `5Boson.N`.

To read one coefficient directly, pass the complete product to `coefficient`. It adds repeated contributions and returns zero for a missing product. The longer product below contributes only to its own coefficient.

```@example guide-rewriting
polynomial = 2left.N + 3left.N + 7left.N * right.N
@assert coefficient(polynomial, right.N) == 0 # hide
@assert coefficient(polynomial, right.N * left.N) == 7 # hide
@assert coefficient(polynomial, left.N) == 5 # hide
coefficient(polynomial, left.N)
```

To name several coefficients and keep their formulas, use `parameterize` in a [reusable procedure](procedures.md).

## Group terms with a shared coefficient

In a [capacitive coupling](../examples/transmon-expansion.md), the same strength $g$ multiplies four different products. Add a detuning $\Delta$ on the left oscillator and expand. Which terms share a coefficient?

```@example guide-rewriting
@variables g Δ
model = Δ * left.N + g * (left.a' - left.a) * (right.a - right.a')
expanded = expand(model)
@assert length(terms(expanded)) == 5 # hide
expanded
```

`collect_like_coefficients` writes the shared strength once and keeps the relative signs inside the parentheses. Use `group_coefficients=true` to get the same result directly from `expand`.

```@example guide-rewriting
grouped = collect_like_coefficients(expanded)
@assert grouped == expand(model; group_coefficients=true)
@assert length(terms(grouped)) == 2 # hide
@assert expand(grouped) == expanded # hide
grouped
```

The five summands become two groups. The detuning stands alone. Inside the coupling, the exchange terms carry $+g$ and the pair terms carry $-g$. The first term in a group determines its overall sign, so a pair term written first would put $-g$ outside the parentheses.

Use `terms(expanded)` to inspect the five individual products and `terms(grouped)` to inspect the two groups. When the same product repeats, use `collect_coefficients` to add its weights before grouping.

## Display a long Hamiltonian

In notebooks, a `QExpr` appears as centered mathematics. Long sums wrap automatically between complete terms. To compare the four interaction terms above, label the Hamiltonian and show at most two terms per line.

```@example guide-rewriting
equation(expanded; terms_per_line=2, max_width=80, label=:H)
```

Each keyword is optional. `max_width` estimates the width of the mathematics, so a single long term can exceed it. The symbol `:H` gives the operator a hat. `equation` controls the display only. Keep using `expanded` in calculations.

## Substitute a symbolic exponent

A symbolic exponent on an operator represents a formal power. When substitution makes the exponent a nonnegative integer, the expression can be rebuilt as an ordered product of that many factors.

```@example guide-rewriting
@variables n
held = Boson.B^n
fixed = substitute(held, n => 2)
@assert fixed == Boson.B * Boson.B # hide
@assert collect_coefficients(2Boson.N + 3Boson.N) == 5Boson.N # hide
held, fixed
```

Try substituting zero. The result becomes the identity on the operator's system. For held `sin`, `cos` and `exp`, see [operator functions](operator-functions.md). For a concrete use of ladder ordering, see [the oscillator vacuum](../examples/oscillator.md).
