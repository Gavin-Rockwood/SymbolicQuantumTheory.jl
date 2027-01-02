# SQT features for analytic recipes in QuantumDevices

## What a recipe should produce

**Coupled transmons → coupled nonlinear oscillators → shorthand coefficients
→ effective Hamiltonian and replacement history.**

Follow the [original coupler notebook](../../demos/two_qubit_one_coupler.ipynb)
from the device Hamiltonian through `H5`.

1. Start with the three coupled transmons in the charge representation.
2. Substitute the oscillator expressions for charge and the Josephson
   cosine. Expand each cosine through fourth order and normal order the
   result. Choose the terms to keep explicitly. The notebook keeps local
   number and Kerr terms, all four qubit–coupler products per link and
   direct qubit–qubit exchange. This gives `H5` in circuit parameters.
3. Replace the long coefficients in `H5` with frequencies, anharmonicities
   and couplings. Derive their definitions from the actual coefficients.
4. Return `H_eff, history`. All three oscillators are still present.
   The recipe ends here. A caller can optimize this Hamiltonian directly
   or use it as input to a later Schrieffer–Wolff (SW) calculation.

The history records exact shorthand replacements. Expanding the names
must reproduce `H5`. Keep the oscillator substitution, Taylor order and
term selection with the recipe so the approximation can be inspected.
Replaying the history cannot recover terms discarded during approximation.

The [single-transmon notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/procedures.ipynb) runs the
first recipe entirely in SQT. The later SW and optimization sections
describe future uses. Changes to QuantumDevices (QD) are out of scope.

The [procedure performance log](to_boson_performance.md) tracks timings
and optimization candidates for the three-mode oscillator conversion.

## Write the calculation as a procedure

For several modes, use [procedure control flow](procedure_control_flow.md)
to build one substitution dictionary, then repeat the per-mode expansion.
The [multimode recipe](../../test/fixtures/procedures/multimode_procedure.yaml) saves
both loops and the optional final simplification.

Use [`@procedure`](../../src/quantum/procedures/procedures.jl) to define a
callable sequence of transformations. In the
notebook, `to_boson` already contains the three cosines we want to expand.
Use the same expressions as targets. The `parameters` tuple below comes
from the coefficient templates in section 2.

```julia
procedure = @procedure begin
    @step substitute to_boson
    @step power_series at=to_boson[q1.Jp] order=4
    @step simplify facts
    @step power_series at=to_boson[q2.Jp] order=4
    @step simplify facts
    @step power_series at=to_boson[qc.Jp] order=4
    @step simplify facts
    @step expand
    @step simplify facts
    @step keep_only to_keep...
    @step parameterize parameters... relations=facts
end

H_eff, history = procedure(H)
```

Each step calls an ordinary Julia function with the current Hamiltonian
as its first argument. For example, `@step power_series at=x order=4`
calls `power_series(current; at=x, order=4)`. Steps accept positional
arguments, keywords and splats. The block above has no algebra arguments,
so it captures step functions and arguments once at definition time.
Each call supplies its own initial Hamiltonian and starts a fresh history.
A user-defined function returning a `QExpr` works the same way as `simplify`.

The [history](../../src/quantum/procedures/history.jl) exposes each operation
and its arguments in `history.steps`. A step returning a Hamiltonian and
replacement history contributes its definitions to the running history.
This lets one procedure call another with `@step other_procedure`.
Only the shorthand definitions participate in `substitute(H_eff, history)`.
Each stage restores its definitions simultaneously, starting at the last
stage. The history retains the step arguments without storing a copy of
each intermediate Hamiltonian.

For a known expression, a direct substitution is enough.

```julia
@variables EC EJ ω
frequency = sqrt(8EC * EJ) - EC
abbreviate = @procedure begin
    @step substitute frequency => ω
end

H_short, history = abbreviate(frequency * b1.N)
history[ω]  # sqrt(8EC * EJ) - EC
```

Ordinary substitution matches the expression wherever it occurs. If
Symbolics has already combined it with other summands, the original
subexpression may be absent. Use `parameterize` to name the entire
coefficient of a specific operator product.

### Pass algebra instances to a procedure

The Hamiltonian is always the first input. List just the additional
algebra instances in the declaration. The names in parentheses are
local arguments. The caller chooses which physical systems they refer
to. For example, isolate the charge coupling of two transmons. Here
`n1` and `n2` are the zero-point charges for the first and second inputs.

```julia
@procedure charge_coupling(q1, q2) begin
    b1 = Boson(:b1)
    b2 = Boson(:b2)
    replacements = Dict(
        q1.N => im * n1 * (b1.a' - b1.a),
        q2.N => im * n2 * (b2.a' - b2.a))
    @step substitute replacements
    @step expand
end

left = Transmon(:left)
right = Transmon(:right)
coupling, history = charge_coupling(left.N * right.N, left, right)
history.algebras.b1.space
history.algebras.b2.N
```

Pass the `QAlgebra` instances themselves. A name like `:left` or a bare
Hilbert space like `left.space` lacks the operator bindings the procedure
uses. The anonymous form is `charge_coupling = @procedure (q1, q2) begin … end`.
With one argument, write `@procedure convert_charge(q) begin … end` or
`@procedure (q,) begin … end`.

With algebra arguments, each call builds the local assignments and step
arguments once using the supplied instances. A block without arguments
captures them once when the procedure is defined. In both forms, each
call returns its own history. Only locally assigned `QAlgebra` instances
appear under `history.algebras`. The helper dictionary stays local.

Different labels distinguish tensor factors. Repeating `Boson(:b1)`
identifies the same space. To choose the output spaces at the call site,
pass them too.

```julia
@procedure charge_to_mode(q, b) begin
    @step substitute q.N => im * n1 * (b.a' - b.a)
end

mode = Boson(:readout)
charge, history = charge_to_mode(left.N, left, mode)
```

Tuple assignment works too, as in `b1, b2 = Boson(:b1), Boson(:b2)`.
Nested procedures combine their named algebras. If two stages give the
same local name to incompatible instances, use distinct names so a later
calculation can retrieve each instance unambiguously.

## Save the recipe for another Julia session

Keep the declaration of a procedure at the point where `@procedure`
receives it. That is where we still have the expressions for the
zero-point amplitudes, the order of the assignments and the names of
the algebra arguments. A completed history only describes one run.

The [transmon notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/procedures.ipynb) uses a single
input `q`. The reusable output is the [YAML recipe](../../test/fixtures/procedures/transmon_procedure.yaml).

```julia
tree = procedure_tree(procedure)
required = procedure_bindings(tree)
save_procedure("transmon.yaml", tree)
```

In a new session, QD can inspect the declaration before binding anything.
Supply the oscillator algebra, the scalar variables and the local
assumptions from the target environment. Pass the actual transmon
instance alongside its Hamiltonian at run time.

```julia
tree = procedure_tree("transmon.yaml")
required = procedure_bindings(tree)
recipe = load_procedure(tree; bindings=(; Boson, EC, EJ, ω, α, facts))
H_eff, history = recipe(H, q1)
```

The file records names and formulas. Bindings stay under the caller's
control. Reusing a different `facts` or `Boson` binding can change the
result, so QD should keep the versions of those definitions with its
device records. The Hamiltonian and output history remain separate from
the recipe. There is no need to serialize a Julia closure or to define a
new global function to reload it.

Parse the math as data and check the supported syntax before building
the callable. Resolve names through local assignments, procedure inputs,
built-in operations and explicit bindings. Never run the file as a Julia
script. Treat any functions supplied by the caller as trusted code.

## Package responsibilities

| Package | Responsibility |
| --- | --- |
| SymbolicQuantumTheory | Declare algebras, transform `QExpr` Hamiltonians, extract scalar definitions and compile numerical operators from supplied local matrices. |
| QuantumDevices | Identify components and recipe inputs, declare physical parameters and controls, choose approximations and retained states, bind the matrices and optimize physical designs. |
| QuantumToolbox | Represent finite numerical operators and states and run numerical dynamics. |

Keep a Hamiltonian as an ordinary `QExpr` and its parameters as Symbolics
scalars. A recipe can be a Julia function. Its extra data consists of
definitions and the assumptions behind each approximation. This keeps
the same tools useful for a single calculation in a notebook.

## 1. Expose the terms that a recipe needs

The current QD model preparation code consumes an ordered product of
operators and a scalar for each term. It also needs the identity of the
component that owns each operator. Give callers a public way to obtain
these pieces without traversing private `QExpr` fields or generating maps.

- Build on [shared scalar coefficients](roadmap.md#shared-scalar-coefficients)
  first. Keep operator expansion separate from scalar expansion so a long
  circuit expression can stay factored. Preserve the written behavior of
  `terms` and `collect_coefficients`.
- Expose a reusable decomposition of a sum. Each entry gives the weight,
  ordered factors and subsystem support, including the support of an
  identity. Preserve powers and adjoints. Provide a way to inspect the
  algebra instance and arguments of each factor. Distinguish two instances
  even if their local operators are both called `a`.
- [`coefficient(H, product)`](../../src/quantum/formalisms/canonical/transformations/parameterize.jl)
  sums repeated contributions for a complete product. A missing product in
  a fully decomposed sum gives zero. A single call to `parameterize` shares
  the decomposition across all requested templates.
- Expose free scalar inputs, including parameters inside operator arguments.
  Exclude bound indices. Distinguish inputs that change operator factors
  from those that only change weights. Report held sums and unsupported
  factors before numerical evaluation.

## 2. Name a coefficient by its complete operator expression

The API takes fresh real Symbolics variables and the operator
expressions they should multiply. Starting at the notebook's `H5`, this
names all nine parameters in one pass.

```julia
@variables ω1 ω2 ωc α1 α2 αc g1c g2c g12

kerr(b) = (b.a'^2 * b.a^2) / 2
exchange(b, c) = b.a' * c.a + b.a * c.a'
link(b, c) = exchange(b, c) - b.a' * c.a' - b.a * c.a

parameters = (
    ω1 => b1.N, ω2 => b2.N, ωc => bc.N,
    α1 => kerr(b1), α2 => kerr(b2), αc => kerr(bc),
    g1c => link(b1, bc), g2c => link(b2, bc), g12 => exchange(b1, b2))

H_eff, history = parameterize(H5, parameters...; relations=facts)

history[ω1]                   # sqrt(8EC1 * EJ1) - EC1
history[α1]                   # -EC1
substitute(H_eff, history)    # equivalent to H5 after expansion
```

The first rule gives a term `ω1 * b1.N`. The Kerr template recovers twice
the coefficient of the quartic product. Each qubit–coupler template checks
all four signs before introducing one real coupling. Put any known complex
phase in the operator template. The extracted multiplier must be real.

`H_eff` is an ordinary `QExpr`. The ordered `history.definitions` contains
entries such as `ω1 => sqrt(8EC1 * EJ1) - EC1`. Index the history by the
fresh symbol to retrieve its definition. This allows two different
parameters to have the same physical expression without losing either entry.

1. Use the declared operator order, combine equal ordered products and
   compare complete terms. Respect system identity, adjoints, multiplicity
   and equivalent orderings of independent systems. Never commute two
   operators on the same system without a rule.
2. For each template, divide each matched scalar by the corresponding
   template weight and require a common result under the supplied facts.
   Reject unresolved equality, overlapping selections or missing terms
   with a diagnostic. Keep all unmatched terms, including energy offsets.
3. Return the new Hamiltonian and ordered definitions. Each definition
   retains its symbol, source expression, matched template, scope and
   conditions. Reject name collisions and cycles. Restoring one stage
   must recover its input up to the declared algebraic identities.
4. Share term decomposition with [coefficient grouping](roadmap.md#shared-scalar-coefficients).
   Equal values alone do not establish a shared physical parameter.
   Naming the coefficient of `N1` must leave both `N2` and `N1*N2`
   untouched even if they have the same scalar.

The current [selection API](../../src/quantum/formalisms/canonical/transformations/selection.jl)
can inspect a single written product today. The
[SW notebook](../../demos/two_qubit_one_coupler_sw.ipynb) provides a separate
test fixture. It constructs `H_circuit` by inserting known definitions into
an oscillator model, which lets us check extraction independently.

```julia
F = collect_coefficients(expand(H_circuit))
ω1_value = coefficient(only(terms(F; proportional_to=b1.N)))
```

In a replay of the SW notebook, this lookup recovered all three
frequencies, all three anharmonicities (with the factor of two) and all
three couplings exactly, as checked against independent Fock matrix
elements. Rebuilding the selected summand and restoring its coefficient
also passed the shared-weight test. Direct subtree substitution changed
the cross-Kerr term. The existing selector also distinguishes `T` from
`bc.a * b1.a'`, so comparison across independent systems needs an explicit
ordering step.

## 3. Optional follow-up recipes

Keep separate stages for the physical circuit, bare Duffing parameters
and effective parameters. Use fresh symbols at each stage so that a bare
frequency and a shifted frequency never overwrite each other. SQT's
`substitute` is simultaneous. Restore definitions in reverse stage order
and evaluate their dependencies in forward order. Allow users to stop
at the bare stage, inspect the physical inputs for a single output, and
substitute fixed values while leaving design variables free. Accept
explicit scalar definitions as well as extracted ones, since a recipe
may derive a frequency from a difference of matrix elements.

For a second recipe, take the returned oscillator Hamiltonian and append
a new stage to its history. In the [Yan et al. example](https://arxiv.org/pdf/1803.09813#page=9),
write $g_1=g_{1c}$ and $g_2=g_{2c}$. Then
eliminate the first-order qubit–coupler couplings while conserving qubit
total occupation and coupler occupation. Keep the direct exchange at second
order. Record the generator, retained block, harmonic denominators, order
and weak-anharmonicity approximation. Project the coupler onto its vacuum
when requesting the two-qubit result. Extract fresh parameters for the
shifted frequencies and exchange. With $\Delta_j=\omega_j-\omega_c$
and $\Sigma_j=\omega_j+\omega_c$, the exchange definition should retain
both virtual paths.

$$
g_{\mathrm{eff}}=g_{12}+\frac{g_1g_2}{2}
\left(\frac1{\Delta_1}+\frac1{\Delta_2}
-\frac1{\Sigma_1}-\frac1{\Sigma_2}\right).
$$

Restoring the effective definitions recovers the effective Hamiltonian
in physical variables. Recover the original Hamiltonian from the saved
input stage. Projection and perturbative truncation discard information.
Transform observables and drive operators with the same SW result before
projecting. A time-dependent frame additionally needs its derivative term.

Add an explicit operation for taking a matrix element on just one
subsystem while leaving a symbolic operator on the remaining systems.
For example, $\langle 0_c | H_{\mathrm{SW}} | 0_c \rangle$ should retain
both qubits and remove the coupler from the endpoints. Evaluate complete
products because $P A B P$ can differ from $P A P B P$. Test with
$\langle 0_c | a_c a_c^\dagger | 0_c \rangle = 1$, even though each
single-factor expectation vanishes. This operation also applies to
transformed drive operators.

## 4. Evaluate many times

Expose ordered input symbols, output expressions and validity conditions
for the composed definitions. Use Symbolics to compile the scalar function
once and optionally generate its Jacobian. Keep the definitions inspectable
in their original stages, sharing common subexpressions during evaluation.
Test repeated evaluations against direct substitution and derivatives
against finite differences away from singularities.

Use [SQT's compiler](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compile_operators.ipynb) with
the chosen tensor order and a dictionary of local operators. Include
complete projected products when the cutoff affects intermediate
states. QD can reuse the callable while the basis and the supplied
matrices stay fixed. If a parameter changes either, QD needs the
dependency information from step 1 to invalidate the affected products.

### Inspect products for the QuantumDevices projection cache

Use the [inspection API](../../docs/guide/rewriting.md#Inspect-one-product-before-projection)
before constructing projected matrices. For each summand from
`terms(expand(H))`, read the scalar with `coefficient(term)` and keep
the tuple from `operator_factors(term)` in order. For `g * A * B' * A`,
both occurrences of `A` and the adjoint on `B` participate in the
projected product. A locally truncated product can miss intermediate
states. Supply the complete product as a binding when that matters.

Skip zero coefficients and handle identities with `is_identity_operator`.
An explicit adjoint factor `f` has `is_adjoint_factor(f) == true`.
Read `operator_properties(f')` in that case and `operator_properties(f)`
otherwise. QuantumDevices interprets the `predicate` and `parameters`
of its own ownership tags. Keep the original factor in the cache key.
The [inspection tests](../../test/quantum/canonical/operator_inspection.jl)
cover the contract between the two packages.

## What QD could do with the result

For one bare transmon in the quartic approximation, the inverse is explicit.

$$
E_C=-\alpha,\qquad E_J=\frac{(\omega-\alpha)^2}{-8\alpha},\qquad \alpha<0.
$$

For coupled systems, optimize the small effective model first. Given a target
vector $y_*$, fit the stored forward map $F(p)$ over allowed physical
parameters $p$. Weight residuals by requested tolerances and allow fixed
values, fabrication bounds, bias branches and multiple operating points.
Report candidate designs, residuals, active constraints and unconstrained
parameter combinations. A zero exchange target by itself cannot determine
all three transmons and the coupling capacitances.

Reject invalid denominators and check dispersive validity at each candidate.
Compare predicted transitions, exchange and relevant observables with a
converged physical model. Report infeasible targets. Offer optimization
directly over physical parameters through the compiled map when feasibility
is more important than independently adjustable effective parameters.

## SQT acceptance checks

1. **Verified with the original transmon calculation.** The procedure with
   three local oscillators reproduced all nine parameters from independent
   matrix elements of `H5`. The restored expression grouped the terms
   differently, so the check compared all 16 product coefficients. Each
   matched exactly. The same checks passed for the procedure taking
   `q1`, `q2` and `qc` as arguments. Repeat calls returned separate
   histories. The [procedure tests](../../test/quantum/procedures.jl) cover
   local scope, argument order and nesting. The [parameter tests](../../test/quantum/canonical/parameterize.jl)
   cover shared coefficients and cross-Kerr terms.
2. Name the SW coefficients, restore the effective model to circuit variables,
   and verify the predicted switch-off bias and a nonzero exchange point.
3. Check a transformed drive, vacuum projection, independent system labels,
   a deliberately shared parameter and a held sum. Keep the entire analytic
   path independent of formal maps and numerical matrices.
4. Demonstrate the one-transmon inverse and evaluate the coupled model at
   several operating points without rerunning SW. Verify that a resonant
   input fails the dispersive check before evaluating a singular expression.
