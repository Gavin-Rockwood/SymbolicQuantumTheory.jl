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

## Use a guarded relation

Label each exchange by the position of the left member of its pair. For example, $B_1$ exchanges positions 1 and 2, and $B_4$ exchanges positions 4 and 5. These pairs share no position, so the two exchanges commute. The same argument would fail for $B_1$ and $B_2$.

Inside `@relations`, write `@when` followed by a comparison and the rule it controls. The first rule below declares an equality between the two possible orders. The second uses an arrow to combine a left and a right marker into one operator when their positions are consecutive.

```@example guide-rewriting
@algebra IndexedWords begin
    @operator B(i)
    @operator L(i)
    @operator R(i)
    @operator PairMarker(i,j)
    @relations begin
        @when (abs(i-j) > 1) B(i)*B(j) == B(j)*B(i)
        @when (j == i+1) L(i)*R(j) => PairMarker(i,j)
    end
end
nothing # hide
```

Compare the two orders by simplifying their difference. At positions $1$ and $4$ the guard holds, so the difference vanishes. With symbolic labels and no separation fact, the difference stays symbolic. The arrow replaces a matching product directly.

```@example guide-rewriting
@variables i j
distant = simplify(IndexedWords.B(1)*IndexedWords.B(4) -
                   IndexedWords.B(4)*IndexedWords.B(1))
pending = simplify(IndexedWords.B(i)*IndexedWords.B(j) -
                   IndexedWords.B(j)*IndexedWords.B(i))
paired = simplify(IndexedWords.L(1)*IndexedWords.R(2))
zero_op = simplify(0 * operator(identitymap(IndexedWords.space))) # hide
@assert distant == zero_op && pending != zero_op # hide
@assert paired == IndexedWords.PairMarker(1,2) # hide
(; distant, pending, paired)
```

Use `==` inside the declaration when either side is a useful way to write the same operator. Both sides must use the same index names. A single product keeps its written order unless you ask to [order it](#Order-with-a-commutator). Outside the declaration Julia's `==` still compares expression structure.

Use `=>` when you want `simplify` to replace a product of two or more indexed operators, including a matching segment of a longer product. Repeating an index name requires that both slots agree. The guard can compare arithmetic expressions with `==`, `!=`, `<`, `<=`, `>` or `>=`. For an example where the right side carries a symbolic weight, see [local spin commutators](../examples/indexed-spins.md).

Each `@when` takes one comparison. If a guard or replacement divides by an index, the rule also needs evidence that the denominator is nonzero. For example, a rule with weight `1/i` can apply at `i = 2`. At zero or with an unconstrained symbolic `i`, the original product stays in place. This check happens before a factor such as `0 * (1/i)` can hide the division.

Use `1/i` for a symbolic quotient. Julia's rational constructor `1//i` works with concrete integer labels. If Symbolics cannot construct the rational, the product stays unevaluated even when the label is known to be nonzero.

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

A named `wildcard` captures a subtree, and `match_pattern` checks the
captures with a constraint. Reuse a name to match the same subtree twice.
For example, `cos(x * x)` matches a cosine with two identical factors when
`x = wildcard(:x)`. Constraints can also compare different captures.

```@example guide-rewriting
x, y = wildcard(:x), wildcard(:y)
distinct = match_pattern(cos(x * y); constraints=(p -> p.x != p.y,))
cosines = cos(Boson.a^2) + 2cos(Boson.a' * Boson.a)
matches = terms(cosines; proportional_to=distinct)
@assert matches == [2cos(Boson.a' * Boson.a)] # hide
matches
```

A wildcard in the exponent of a literal operator captures the length of
its written run. Missing bases bind to zero. Equal creation and
annihilation counts preserve occupation.

```@example guide-rewriting
n, m = wildcard(:n), wildcard(:m)
balanced = match_pattern((Boson.a')^n * Boson.a^m; constraints=(p -> p.n == p.m,))
occupation_terms = keep_only(H, balanced)
changing_terms = set_zero(H, balanced; exact=true)
@assert occupation_terms == 3Boson.N # hide
@assert changing_terms == Boson.a + Boson.a^2 # hide
(; occupation_terms, changing_terms)
```

To read one coefficient directly, pass the complete product to `coefficient`. It adds repeated contributions and returns zero for a missing product. The longer product below contributes only to its own coefficient.

```@example guide-rewriting
polynomial = 2left.N + 3left.N + 7left.N * right.N
@assert coefficient(polynomial, right.N) == 0 # hide
@assert coefficient(polynomial, right.N * left.N) == 7 # hide
@assert coefficient(polynomial, left.N) == 5 # hide
coefficient(polynomial, left.N)
```

To name several coefficients and keep their formulas, use `parameterize` in a [reusable procedure](procedures.md).

## Inspect one product before projection

A finite basis can hide an intermediate state. For instance, creation
can take the highest retained oscillator state outside the basis, and
annihilation can bring it back. To look up the matrix of that complete
product, you need to know exactly which factors occur and in what order.

Use `coefficient(term)` for the scalar and `operator_factors(term)` for
the ordered tuple. The rightmost operator acts first. Reading the tuple
leaves repeated factors and adjoints in place.

```@example guide-rewriting
term = 3 * Boson.a * Boson.a'
word = operator_factors(term)
@assert word == (Boson.a, Boson.a') # hide
@assert coefficient(term) == 3 # hide
@assert coefficient(term) * prod(word) == term # hide
(coefficient(term), word)
```

For a Hamiltonian, first call `terms(expand(H))` and inspect each
summand separately. A scalar has no operator factors. A typed identity,
including `Boson.a^0`, keeps its space. A typed zero also keeps its
space. Once domain conditions are resolved, you can skip terms with
zero coefficients before looking up operators. For example, a zero
multiplied by a guarded reciprocal still needs a nonzero denominator.
Substitute a nonnegative integer for a symbolic exponent before
inspecting a power.

### Read an operator's declarations

To check whether an operator is unitary or Hermitian, ask SQT directly.
The algebra at the start of this article declares both properties for
`Boson.X`. The product below is also unitary because its scalar
prefactor has modulus one.

```@example guide-rewriting
@assert is_unitary(Boson.X) && is_hermitian(Boson.X)
@assert is_unitary(im * Boson.X)
@assert !is_hermitian(im * Boson.X)
@assert is_hermitian(Boson.a + Boson.a')
(is_unitary(Boson.a), is_hermitian(Boson.a))
```

Both checks return `false` when SQT cannot establish the property.
You can supply additional evidence with `is_unitary(A, facts)` or
`is_hermitian(A, facts)`, where `facts` is a `Relations` object.
Taking the adjoint of $a+a^\dagger$ exchanges the two summands, leaving
the sum unchanged. For a product, factor order still matters. Two
Hermitian factors can have a non-Hermitian product.

Two components may both call their annihilation operator `a`. A custom
property can record which component owns each operator. Here the first
parameter identifies the component and the second names the local operator.

```@example guide-rewriting
mode = HilbertSpace(:mode)
lowering = operator(:a, mode; properties=(Property(:owner, :resonator, :a),))
factor = first(operator_factors(lowering' * lowering))
atom = is_adjoint_factor(factor) ? factor' : factor
owner = only(p for p in operator_properties(atom) if p.predicate === :owner)
@assert owner.parameters == (:resonator, :a) # hide
@assert is_identity_operator(lowering^0) # hide
owner.parameters
```

Use `is_identity_operator` to recognize an identity before reading
declarations. `operator_properties` accepts a named operator and returns
an immutable tuple of the declarations stored by SQT. For instance,
`:unitary` gives both `:isometry` and `:coisometry`. Custom tags keep
their predicate and ordered parameters. An explicit adjoint needs
unwrapping, as above.
Keep the original factor for the [projected product](representations.md#Keep-paths-through-discarded-states)
so that the lookup still distinguishes creation from annihilation.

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
