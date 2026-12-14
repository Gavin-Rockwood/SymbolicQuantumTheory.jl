# Adding an operator and state family

The shared algebra, state, expression, operation, and function layers define
interfaces. `src/families/` contains concrete definitions that use those
interfaces. The oscillator folder owns ladder rules, oscillator quadratures
and number/coherent families. The configuration folder owns the independent
Cartesian-line declaration and position/momentum families. The canonical
folder retains the combined compatibility facade and reuses those hooks;
it does not reinterpret the old quadratures as unitful position and momentum.
Angular momentum and Pauli each have a separate folder. Finite fermion
models remain in the typed Fock implementation and do not imply a general
symbolic fermion family. See [coordinate and oscillator transformations](coordinate_transformations.md).

To add a built-in family, give it a directory with an explicit `family.jl`
entry point and add one include to `src/families/families.jl`. Keep its
algebra, state rules, notation, and any specialized formulas there. Put matching
tests under `test/families/` and include them from `test/runtests.jl`. An
external family can use the same interfaces without editing package sources.
Family-specific formulas may repeat when that avoids coupling two families.
Share mathematical operations only when their contract is genuinely generic.

## Shared extension points

- `Algebra` takes generator names, adjoints, and native rewrite rules. A
  `product_rule(a,b)` can handle adjacent generators on its owning space.
  A `family_factory(space,name)` can choose a state family and a
  `representation(generator,target)` can provide explicit operator-basis
  conversions. Declare the supported symbols with `basis_targets`. Return
  `nothing` for a generator which is already native to a recognized basis.
  Optional `generator_notation(name,latex)` returns a rendered
  `(label=..., scripted=...)` pair or `nothing` for default notation. Set
  `scripted=true` when the label already has a superscript.
- `EigenFamily` declares label validation, normalization, optional eigenvalue
  functions, and optional `overlap_hook(a,b)`, `action_hook(a,k)`, and
  `expectation_hook(a,k)`. An inapplicable hook returns `nothing`. An action
  must preserve the operator–ket product signature. An expectation hook
  returns a scalar. Existing eigenvalue and formal-overlap fallbacks still apply.
- `ladder_basis=(lower,raise,number)` and `spin_basis=(x,y,z)` are optional
  `Algebra` capabilities for the existing bosonic CCR occupation and Pauli
  transition solvers. They take declared generator names in the indicated
  order. Opt in only when the generators obey the corresponding relations.
  They are not required for a family, and do not make the solver infer relations.

Here is a family with one declared action and one expectation rule. No core
symbol needs to recognize its name.

```julia
using SymbolicQuantumTheory

function step_family(h, name)
    name === :step || throw(ArgumentError("unknown step family"))
    o = operators(h)
    label(k) = only(k.atom.data.labels)
    action(a, k) = isequal(a, o.jump) ? ket(k.atom.data.family, label(k) + 1) : nothing
    mean(a, k) = isequal(a, o.cost) ? label(k)^2 : nothing
    EigenFamily(h, name;
        validator=labels -> length(labels) == 1 && only(labels) isa Integer,
        action_hook=action, expectation_hook=mean)
end

alg = Algebra(generators=(:jump, :cost), adjoints=(cost=:cost,), family_factory=step_family)
h = HilbertSpace(:steps; algebra=alg)
o = operators(h)
f = eigenfamily(h, :step)
k = ket(f, 3)
@assert simplify(o.jump*k) == ket(f, 4)
@assert expectation(o.cost, k) == 9
```

The generic layer does not derive an undeclared expectation or state
representation from generator relations. The current oscillator coherent
expectation and angular ladder formulas are family implementations, not a
general derivation engine. `ContinuousSpace` and the finite Fock/geometry
convenience APIs can select public default algebra constructors without
depending on any family's internal rules.
