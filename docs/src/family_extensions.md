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

Use [`@algebra`](custom_algebras.md) to declare a new algebra and register
its state families in one block. The patterns below also work when families
are declared separately or attached directly to an existing space.

## Independent states and families

Use a family when many states share a rule. For a single state, pass a tuple
of operator–value pairs to `ket` or `bra`.

```julia
using SymbolicQuantumTheory
h = HilbertSpace(:mode; algebra=canonical_algebra())
o = operators(h)
H = o.x^2 + o.p^2
energy = EigenFamily(H; name=:energy, eigenvalue=n -> 2n+1, orthogonal=true)
@assert energy(1) == ket(energy, 1)
@assert simplify(H * energy(1)) == 3 * energy(1)
ψ = ket(:ψ, h; eigenvalues=(H => 3,))
@assert simplify(H * ψ) == 3ψ
```

`EigenFamily(O)` uses the label as the eigenvalue. An atomic operator supplies
its name. Composite expressions display unqualified labels unless you supply
`name` or `notation`. For joint states, pass observables on a common support
and one function per observable, e.g.
`EigenFamily(A, B; eigenvalues=((i,j) -> i, (i,j) -> j))`.
Every function receives all labels. A validator receives the tuple of labels.

These declarations assert spectral relations. SQT matches the whole observable
structurally before inferring eigenvalues from its parts. The declaration of
an eigenvalue of a sum leaves its individual terms unconstrained. SQT does
not compute the spectrum or verify simultaneous diagonalizability. Each
independent declaration creates a fresh family, even with the same name.

## Declare a reusable template with `@eigenfamily`

Write operator–ket actions directly in an `@eigenfamily` block. In the
transmon charge basis, `charge(n::Int)` accepts one `Int` label and
`orthogonal = true` makes the unit-normalized kets mutually orthogonal.
At least one rule must give an eigenvalue by leaving the ket unchanged on
the right and multiplying it by a scalar, optionally omitting a factor of
one. The first rule below declares the charge eigenvalue. The second
implements Hermitian tunneling as the average of the two charge translations.

```julia
using SymbolicQuantumTheory

@eigenfamily charge(n::Int) operators=o begin
    orthogonal = true
    o.charge * charge(n) => n * charge(n)
    o.jump * charge(n) => (charge(n + 1) + charge(n - 1)) / 2
end

alg = Algebra(canonical_algebra();
    generators=(:charge, :jump), adjoints=(charge=:charge, jump=:jump),
    families=(charge=charge,))
q1 = HilbertSpace(:q1; algebra=alg)
f = eigenfamilies(q1)
@assert f.charge(-1) == ket(q1, :charge, -1)
@assert f.number(2) == fock_state(q1, 2)
@assert f.charge(-1)' == bra(q1, :charge, -1)
@assert simplify(operators(q1).jump * f.charge(0)) == (f.charge(1) + f.charge(-1)) / 2
```

`operators=o` introduces an alias for the operators of whichever space the
template is bound to. In a rule, `n` is the incoming label and `charge(...)`
on the right builds another member of the same bound family. The algebra
declares the actual generators and their adjoints explicitly.

The macro binds `charge` to an `EigenFamilyTemplate`. Registering it lets
`eigenfamily(q1, :charge)` and `eigenfamilies(q1).charge` find the same family
on `q1`. Each space gets its own bound `EigenFamily`. You can also call
`charge(q1)` directly to bind a fresh family with an independent identity.

```julia
q2 = HilbertSpace(:q2; algebra=alg)
q2_charge = eigenfamily(q2, :charge)
@assert q2_charge(0) != f.charge(0)
@assert simplify(operators(q2).charge * q2_charge(2)) == 2 * q2_charge(2)
@assert charge(q1)(0) != f.charge(0)
```

The [transmon notebook](../../examples/transmon_from_scratch.ipynb) uses
a standalone `@algebra` with directed charge translations and derives the
Josephson operator from their average.

## Declare a family on an existing space

When the operators already exist, omit `operators=o`. This form reads the
operator expressions from the surrounding scope and binds `local_charge`
directly to a fresh `EigenFamily` on their space.

```julia
o = operators(q1)
@eigenfamily local_charge(n::Int) begin
    orthogonal = true
    o.charge * local_charge(n) => n * local_charge(n)
    o.jump * local_charge(n) => (local_charge(n + 1) + local_charge(n - 1)) / 2
end
@assert simplify(o.charge * local_charge(-1)) == -local_charge(-1)
```

## Use the `EigenFamily` constructor

Once a space exists, supply operator–function pairs to `actions`. For a
normalized ket without a degeneracy label, the function receives a callable
ket builder for the family followed by the incoming labels. The default
eigenvalue of `o.charge` is the charge label.

```julia
o = operators(q1)
independent_charge = EigenFamily(o.charge; labels=Int, orthogonal=true,
    actions=(o.jump => ((ket, n) -> (ket(n + 1) + ket(n - 1)) / 2),))
@assert simplify(o.charge * independent_charge(-1)) == -independent_charge(-1)
@assert simplify(o.jump * independent_charge(0)) ==
    (independent_charge(1) + independent_charge(-1)) / 2
```

## Named defaults and algebra extension

The `EigenFamily` constructor also accepts a symbolic generator name and
returns an `EigenFamilyTemplate`. At lookup, the declaration and its action
names, such as `jump`, resolve against the space's generators.

```julia
using SymbolicQuantumTheory
alg = Algebra(canonical_algebra();
    generators=(:charge, :jump), adjoints=(charge=:charge, jump=:jump),
    families=(charge=EigenFamily(:charge; labels=Int, orthogonal=true,
        actions=(jump=(ket, n) -> (ket(n + 1) + ket(n - 1)) / 2,)),))
q = HilbertSpace(:q; algebra=alg)
f = eigenfamilies(q)
@assert f.charge(-1) == ket(q, :charge, -1)
@assert simplify(operators(q).jump * f.charge(0)) == (f.charge(1) + f.charge(-1)) / 2
```

`keys(f)` lists the registered names. A registry entry can be a template or
any constructor that accepts the space and returns a family on it. Repeated
lookups share identity by space and registered name. Use
`eigenfamily(q, :charge)` to build just one family.
The legacy `family_factory(h, name)` handles names absent from the declarations.
Its dynamic names are omitted from enumeration.

An extension appends generators and inherits the parent's algebra rules.
Family and parameter entries override by name. Product callbacks run child
first, and inherited callbacks retain their original generator scope.
Return `nothing` to delegate to the next product, notation, conversion,
or legacy factory callback. Exceptions propagate.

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
  functions and actions, and optional `overlap_hook(a,b)`, `action_hook(a,k)`, and
  `expectation_hook(a,k)`. An inapplicable hook returns `nothing`. An action
  must preserve the operator–ket product signature. An expectation hook
  returns a scalar. Existing eigenvalue and formal-overlap fallbacks still apply.
- `ladder_basis=(lower,raise,number)` and `spin_basis=(x,y,z)` are optional
  `Algebra` capabilities for the existing bosonic CCR occupation and Pauli
  transition solvers. They take declared generator names in the indicated
  order. Opt in only when the generators obey the corresponding relations.
  They are not required for a family, and do not make the solver infer relations.

The generic layer does not derive an undeclared expectation or state
representation from generator relations. The current oscillator coherent
expectation and angular ladder formulas are family implementations, not a
general derivation engine. `ContinuousSpace` and the finite Fock/geometry
convenience APIs can select public default algebra constructors without
depending on any family's internal rules.
