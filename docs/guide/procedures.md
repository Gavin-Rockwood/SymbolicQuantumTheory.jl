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

## Loop over several modes

Take two transmons and a coupler. Give all three the same energies to keep the example short. Their operator labels still distinguish the modes. We can prepare a charge and a cosine substitution for each mode using one loop.

```@example guide-procedures
@algebra ChargeMode begin
    @operator Nc :hermitian
    @operator S :unitary
    @derived Jp = (S + S') / 2
end

Ts = [ChargeMode(:left), ChargeMode(:right), ChargeMode(:coupler)]
Bs = [Boson(:b1), Boson(:b2), Boson(:bc)]
ϕzpfs = fill((2EC / EJ)^(1//4), length(Ts))
nzpfs = [1 / (2ϕ) for ϕ in ϕzpfs]
H3 = sum(4EC * q.Nc^2 - EJ * q.Jp for q in Ts)
collect_terms = true;
```

The first loop builds six rules for **one simultaneous substitution**. The second loop adds **three successive Taylor expansions**. Each step remembers the cosine at its own index. Inspect the three recorded targets below.

```@example guide-procedures
@procedure multimode begin
    rules = Dict()
    for i in eachindex(Ts, Bs, nzpfs, ϕzpfs)
        rules[Ts[i].Nc] = im * nzpfs[i] * (Bs[i].a' - Bs[i].a)
        rules[Ts[i].Jp] = cos(ϕzpfs[i] * (Bs[i].a' + Bs[i].a))
    end
    @step substitute rules

    for i in eachindex(Ts)
        @step power_series at=rules[Ts[i].Jp] order=4
    end
    if collect_terms
        @step expand
        @step simplify facts
    end
end

quartic_H, log3 = multimode(H3)
@assert length(only(log3.steps[1].args)) == 6
@assert length(log3.steps) == 6
[step.kwargs.at for step in log3.steps[2:4]]
```

The saved YAML recipe keeps both loops and the conditional. For a procedure without algebra arguments, the branch is selected when you define or load the recipe. Reload it with `collect_terms=false` to skip the final expansion and simplification. The three fourth-order Taylor steps still run.

```@example guide-procedures
multimode_path = joinpath(mktempdir(), "multimode_procedure.yaml")
save_procedure(multimode_path, multimode)
@assert procedure_tree(multimode_path) == procedure_tree(multimode) # hide
inputs = (; Ts, Bs, nzpfs, ϕzpfs, collect_terms, facts)
reloaded = load_procedure(multimode_path; bindings=inputs)
@assert first(reloaded(H3)) == quartic_H

short = load_procedure(multimode_path; bindings=merge(inputs, (; collect_terms=false)))
_, short_log = short(H3)
@assert length(short_log.steps) == 4
(length(log3.steps), length(short_log.steps))
```

## Drop an energy offset

An inline step uses `@step H -> …` to name the expression entering the step. Here `qidentity(H)` selects its identity. Expand and simplify first to expose the offset as an identity summand, then remove it before grouping terms. Version 2 YAML stores the argument name and body expression. Saved recipes recognize `qidentity` without an external binding. Supply any other named functions through `bindings` when reloading.

```@example guide-procedures
@procedure remove_offset begin
    @step expand
    @step simplify
    @step H -> set_zero(H, qidentity(H); exact=true)
end

shifted_H = q1.N + q2.N + 3
centered_H, _ = remove_offset(shifted_H)
@assert centered_H == q1.N + q2.N # hide
offset_path = joinpath(mktempdir(), "remove_offset.yaml")
save_procedure(offset_path, remove_offset)
@assert first(load_procedure(offset_path)(shifted_H)) == centered_H # hide
centered_H
```

## Replay a pulse calculation

A pulse recipe can be reused even when the drive changes. Consider a
two-level Hamiltonian $H(t)=Z+g\,t X$ over $[0,T]$, with $\hbar=1$.
The $Z$ term stays constant while the $X$ term ramps up. The order in
which they act matters because $Z$ and $X$ do not commute.

Choose the second-order Magnus generator so we can check both the
area of the ramp and the first correction from time ordering.

```@example guide-procedures
@algebra RampQubit HilbertSpace(:ramp; dimension=2) begin
    @operator X :hermitian
    @operator Z :hermitian
end

@variables t T g
ramp = RampQubit.Z + (g * t) * RampQubit.X

@procedure pulse_generator begin
    @step propagator (0, T) time=t
    @step magnus order=2 generator=true
    @step evaluate_integrals
end

pulse_path = joinpath(mktempdir(), "ramp.yaml")
save_procedure(pulse_path, pulse_generator)
@assert procedure_bindings(pulse_path) == [:T, :t] # hide
procedure_bindings(pulse_path)
```

Pass the same **time variable** used in `ramp`. The propagator binds
`t` inside the Hamiltonian. The gate duration `T` remains adjustable.
The amplitude `g` comes from the input Hamiltonian, so it needs no
separate entry in the recipe.

Older files can list the evolution functions themselves as external
names. The loader checks that list against the original order of first
use. Use `procedure_bindings(path)` to see which inputs to supply today.

```@example guide-procedures
replay = load_procedure(pulse_path; bindings=(; T, t))
Ω, pulse_history = replay(ramp)
@assert length(pulse_history.steps) == 3 # hide
Ω
```

For this linear ramp, the generator through second order is

$$
\Omega = -i\left(TZ+\frac{gT^2}{2}X\right)
       + \frac{gT^3}{12}[Z,X].
$$

The polynomial integrations are exact. Truncating the Magnus series
still introduces an approximation. To check the recipe, compare its
gate with the matrix exponential of this same generator.

```@example guide-procedures
x = [0 1; 1 0]
z = [1 0; 0 -1]
operators = Dict(RampQubit.X => x, RampQubit.Z => z)
gate = SymbolicQuantumTheory.compile(exp(Ω), RampQubit, operators; free_parameters=[g, T])
strength, duration = 0.4, 0.25
expected = -im * (duration*z + strength*duration^2*x/2) +
    strength*duration^3 * (z*x - x*z)/12
@assert gate(strength, duration) ≈ exp(expected)
gate(strength, duration)
```

The YAML stores the recipe. Each session supplies its own operators,
parameters and numerical solver. For a [smooth pulse](representations.md#Reuse-a-smooth-pulse-across-amplitudes),
use `factor_integrals` to separate fixed operators from scalar
integrals and pass the remaining integrals to `SymbolicQuantumTheory.compile` with an
`integrator`. To return a gate directly, replace the Magnus step with
`@step dyson order=2` or [`@step fer order=2`](fer.md) and skip the
final `exp`. Dyson gives a truncated sum and Fer gives an ordered
product of exponentials.
