# Evaluate a function of an operator

What is $\cos(\hat N)|2\rangle$? Since $|2\rangle$ is a number eigenstate, the result is $\cos(2)|2\rangle$. The same rule applies to sine and the exponential. For a more general state or operator, ask for a Taylor polynomial when you want explicit powers.

## Apply a function to an eigenstate

Declare a number operator $\hat N$ with eigenvalue $n$ on $|n\rangle$. The expression `cos(Boson.N)` holds the operator function until you apply it or choose an expansion.

```@example guide-operator-functions
using SymbolicQuantumTheory
using Symbolics: Num, @variables

@algebra Boson begin
    @operator N :hermitian
    @operator a
    @basis fock(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * fock(n - 1)
        @action a' => sqrt(n + 1) * fock(n + 1)
    end
end

ket2 = Boson.fock(2)
exact = simplify(cos(Boson.N) * ket2)
@assert exact == cos(Num(2)) * ket2 # hide
@assert simplify(sin(Boson.N) * ket2) == sin(Num(2)) * ket2 # hide
exact
```

The result keeps the exact scalar $\cos(2)$. Use `numerical` when you need its decimal value. The ket and its label are unchanged.

```@example guide-operator-functions
decimal = numerical(exact)
@assert decimal == cos(2.0) * ket2 # hide
decimal
```

**Try the vacuum.** What if the eigenvalue is zero? The exponential is one, so it leaves the vacuum unchanged. With label two it supplies a phase instead.

```@example guide-operator-functions
@variables θ
vacuum = Boson.fock(0)
rotation = exp(im * θ * Boson.N)
@assert simplify(rotation * vacuum) == vacuum # hide
@assert simplify(rotation * ket2) == (cos(2θ) + im * sin(2θ)) * ket2 # hide
simplify(rotation * ket2)
```

## Approximate a chosen occurrence

The sum $\hat X=\hat a+\hat a^\dagger$ can change the occupation. To use $\cos(\hat X)$ at degree two, take $1-\hat X^2/2$. Select the cosine occurrence with `find` and pass it as `at` to preserve the other operator function.

```@example guide-operator-functions
X = Boson.a + Boson.a'
expression = cos(X) + rotation
target = only(find(expression, cos(@...)))
polynomial = power_series(expression; order=2, at=target)
@assert only(find(polynomial, exp)) == rotation # hide
polynomial
```

`power_series` chooses the degree of the approximation about zero. `expand` distributes the resulting products in their written order, including both mixed terms of $\hat X^2$. See [rewriting operator expressions](rewriting.md) for selection and distribution, or [the transmon expansion](../examples/transmon-expansion.md) for a cosine truncated at degree four.
