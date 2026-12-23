# Reusable procedures and YAML

Suppose you need the transition frequency $\omega$ and anharmonicity $\alpha$ of several transmons. Write the approximation once, then supply each Hamiltonian and its algebra instance. The result comes with a history that connects the short parameter names to their circuit formulas.

## Start with one transmon

At zero offset charge, $\hat H=4E_C\hat N^2-E_J\cos\hat\varphi$. Here `Jp` represents the cosine. We work in units with $\hbar=1$ and assume $E_J\gg E_C$ so low-energy states stay near the potential minimum.

```@example guide-procedures
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Transmon begin
    @operator N :hermitian
    @operator Jp :hermitian
end

@algebra Boson begin
    @operator a
    @derived N = a' * a
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
end

@variables EC EJ ω α
facts = Relations(positive=(EC, EJ))
q1 = Transmon(:q1)
H = 4EC * q1.N^2 - EJ * q1.Jp
```

## Build the approximation

The [quartic transmon example](../examples/transmon-expansion.md) derives the zero-point amplitudes below. We substitute oscillator operators, expand the cosine through fourth order and move creation operators to the left. Then we keep the two occupation-dependent terms that preserve excitation number.

Each `@step` receives the previous result as its first argument. For example, `@step simplify facts` calls `simplify(current, facts)`. The first argument to `approximate(H, q1)` starts the calculation. The second binds `q` to the actual transmon whose operators appear in `H`.

```@example guide-procedures
@procedure approximate(q) begin
    b = Boson(:b)
    ϕzpf = (2EC / EJ)^(1//4)
    nzpf = 1 / (2ϕzpf)
    to_boson = Dict(
        q.N  => im * nzpf * (b.a' - b.a),
        q.Jp => cos(ϕzpf * (b.a' + b.a))
    )
    quartic = b.a'^2 * b.a^2
    to_keep = (b.N, quartic)
    parameters = (ω => b.N, α => quartic / 2)

    @step substitute to_boson
    @step power_series at=to_boson[q.Jp] order=4
    @step simplify facts
    @step expand
    @step simplify facts
    @step keep_only to_keep...
    @step parameterize parameters... relations=facts
end

H_eff, history = approximate(H, q1)
@assert length(history.steps) == 7 # hide
@assert history.steps[2].kwargs.order == 4 # hide
@assert keys(history.algebras) == (:b,) # hide
H_eff
```

Why divide the quartic product by two? On a number state it gives $n(n-1)$ before division. The template `α => quartic / 2` therefore gives $E_n=\omega n + \alpha n(n-1)/2$, so $\alpha=E_2-2E_1+E_0$.

## Read the history

`history.steps` records the operations and arguments. `history.definitions` holds the ordered shorthand definitions. Look up the two formulas by their symbols, with the frequency first.

```@example guide-procedures
@assert isequal(history[ω], sqrt(8EC * EJ) - EC) # hide
@assert isequal(history[α], -EC) # hide
QExpr.([history[ω], history[α]])
```

Each call builds its local helpers using the supplied transmon. Retrieve the oscillator through `history.algebras.b`. Substituting the definitions restores the circuit parameters in the approximation. Higher cosine powers, the constant and the discarded transitions stay absent.

```@example guide-procedures
mode = history.algebras.b
restored = simplify(substitute(H_eff, history), facts)
@assert isequal(coefficient(restored, mode.N), history[ω])
@assert isequal(coefficient(restored, mode.a'^2 * mode.a^2), -EC / 2) # hide
restored
```

## Name only the intended coefficient

`coefficient(H, product)` sums contributions to one complete product after [operator ordering](rewriting.md). `parameterize` names the coefficients of selected products. Try giving three terms the same scalar and naming only the first.

```@example guide-procedures
@variables g ν
other = Boson(:other)
shared = g * mode.N + g * other.N + g * mode.N * other.N
named, definitions = parameterize(shared, ν => mode.N)
@assert isequal(definitions[ν], g) # hide
@assert isequal(coefficient(named, mode.N), ν) # hide
@assert isequal(coefficient(named, other.N), g) # hide
@assert isequal(coefficient(named, mode.N * other.N), g) # hide
named
```

Only the local number term gained the name $\nu$. Both the other mode and the longer product kept $g$. Use fresh symbols and disjoint templates. A template can contain several products if they all occur with one common multiplier.

## Save the calculation

`procedure_tree` returns a copy of the Julia declaration as an `Expr`. Save the procedure or its tree to YAML. This example uses a temporary directory. Choose a persistent path to keep the file between sessions.

```@example guide-procedures
tree = procedure_tree(approximate)
path = joinpath(mktempdir(), "transmon.yaml")
save_procedure(path, tree)
@assert tree == procedure_tree(path) # hide
@assert procedure_bindings(path) == [:Boson, :EC, :EJ, :ω, :α, :facts] # hide
procedure_bindings(path)
```

The file lists external **names** and stores the steps in order. For example, the following excerpt records the cosine target and degree as Julia expressions.

```yaml
  - step: "power_series"
    kwargs:
      at: "to_boson[q.Jp]"
      order: "4"
  - step: "simplify"
    args:
      - "facts"
```

## Reload for another device

In a fresh Julia session, run the declarations in the first block and set `path` to your saved file. Supply the six external values explicitly. The input `q` comes from the call, and the procedure creates `b` locally.

Try a second transmon with both energies doubled. Their ratio stays fixed, so the zero-point amplitudes still apply. The frequency and anharmonicity should both double.

```@example guide-procedures
bindings = (; Boson, EC, EJ, ω, α, facts)
loaded = load_procedure(path; bindings)
q2 = Transmon(:q2)
H2 = 2 * (4EC * q2.N^2 - EJ * q2.Jp)
H_eff2, history2 = loaded(H2, q2)
@assert iszero(simplify(history2[ω] - 2 * (sqrt(8EC * EJ) - EC), facts; expand=true)) # hide
@assert isequal(history2[α], -2EC) # hide
simplify(substitute(H_eff2, history2), facts)
```

`load_procedure(tree; bindings)` also works in memory. The loader interprets a restricted set of expressions without `eval` or a search through module globals. It accepts arithmetic, operator adjoints, tuples, dictionaries and named calls. It rejects comprehensions, arbitrary macro calls and computed function calls. Only supply trusted bindings. A saved step can invoke a function you provide by name.
