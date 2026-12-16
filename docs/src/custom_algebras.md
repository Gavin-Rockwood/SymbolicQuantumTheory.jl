# Declaring a custom algebra

Use `@algebra` to describe generators, operator relations, and state actions
in one declaration. The macro binds an `Algebra`. The alias introduced by
`operators=o` resolves to operators on the space where each rule is used.

```julia
using SymbolicQuantumTheory

@algebra oscillator operators=o begin
    @generators a adag N
    @adjoints begin
        a => adag
        N => N
    end
    @commutation_rules begin
        [o.a, o.adag] => 1
        [o.N, o.a] => -o.a
        [o.N, o.adag] => o.adag
    end
    @product_rules begin
        o.adag * o.a => o.N
    end
    @eigenfamily number(n::Int) begin
        orthogonal = true
        validator = labels -> only(labels) >= 0
        o.N * number(n) => n * number(n)
        o.a * number(n) => (n == 0 ? 0 * number(n) : sqrt(n) * number(n - 1))
        o.adag * number(n) => sqrt(n + 1) * number(n + 1)
    end
    @derived begin
        X = (o.a + o.adag) / sqrt(2)
    end
end

mode = HilbertSpace(:mode; algebra=oscillator)
b = operators(mode)
number_ket = eigenfamilies(mode).number
@assert b.a' == b.adag
@assert simplify(b.adag * b.a) == b.N
@assert commutator(b.a, b.adag) == identityoperator(mode)
@assert simplify(b.a * number_ket(2)) == sqrt(2) * number_ket(1)
@assert b.X == (b.a + b.adag) / sqrt(2)
```

`@generators` lists atomic operator names. In `@adjoints`, the mapping
`a => adag` declares both directions and `N => N` declares self-adjointness.
Omitted adjoints remain formal. Use `@invertible` with a list of generator
names to enable operations that require invertibility. Use product rules
to give explicit reductions of inverse pairs.

For a derived operator, `operators(mode).X` returns its defining
expression on `mode`. Its actions and adjoint follow from its terms. Use
`expand(b.X * number_ket(2))` to distribute the product over the sum before
simplifying individual ladder actions. A nested `@eigenfamily` uses the enclosing operator alias and registers
the name automatically. The same declaration binds independently on
each space. See the [family extension guide](family_extensions.md) for
standalone templates and direct declarations on existing spaces.

## Orienting relations

Each product equation specifies an ordered pair. `o.X * o.Y => im * o.Z`
rewrites that pair, and `o.X^2 => 1` is shorthand for a product of `o.X`
with itself. A commutation equation `[o.A, o.B] => R` rewrites
`o.A * o.B` as `o.B * o.A + R`. In an anticommutation section the same
syntax rewrites it as `R - o.B * o.A`. A self-anticommutator
`[o.A, o.A] => R` gives the square `R/2`. Scalar replacements act as
multiples of the identity on the relevant space.

Use `simplify` to apply the declared relations or `commutator` and
`anticommutator` to compute brackets. Choose one direction for each bracket
relation. The declaration supplies rewrite rules and state actions. You
can check their consistency by testing those relations symbolically and
against a representation, as in the [custom algebras notebook](../../examples/custom_algebras.ipynb).

## Reusing rule templates

The three rule macros can also declare reusable templates on their own.
Supply a `name` and an `operators` alias, then pass each template or a tuple
of templates to the matching `Algebra` keyword. Generator names are resolved
on the space where the installed rules are used.

```julia
@anticommutation_rules fermionic_brackets operators=o begin
    [o.c, o.cd] => 1
end

@product_rules fermionic_squares operators=o begin
    o.c^2 => 0
    o.cd^2 => 0
end

fermion = Algebra(; generators=(:c, :cd), adjoints=(c=:cd, cd=:c),
    anticommutation_rules=fermionic_brackets, product_rules=fermionic_squares)
f = HilbertSpace(:fermion; dimension=2, algebra=fermion)
c = operators(f)
@assert anticommutator(c.c, c.cd) == identityoperator(f)
@assert simplify(c.c * c.c) == 0 * identityoperator(f)
```

## Extending an algebra and adding metadata

Use `@algebra name parent=base operators=o begin ... end` to build on
another algebra. You can refer to inherited generators and families on
spaces using the resulting algebra. An extension can override named family
and parameter entries.

```julia
@algebra quadratures parent=oscillator operators=o begin
    @generators x
    @adjoints begin
        x => x
    end
    @parameters begin
        scale = 1 / sqrt(2)
    end
    @representation ladder begin
        o.x => scale * (o.a + o.adag)
    end
    @notation begin
        x => (label=latex ? "\\hat{x}" : "x̂", scripted=false)
    end
    ladder_basis = (:a, :adag, :N)
end

h = HilbertSpace(:quadratures; algebra=quadratures)
p = operators(h)
@assert rewrite(p.x; basis=:ladder) == (p.a + p.adag) / sqrt(2)
@assert simplify(p.N * eigenfamilies(h).number(2)) == 2 * eigenfamilies(h).number(2)
```

`@parameters` defines lexical values for expressions in its declaration.
A child override changes the child’s parameter metadata. Inherited rules
and callbacks still refer to values from their original declaration.
`@representation` registers directed substitutions for a target accepted
by `rewrite`. Each left-hand side names a generator through the operator
alias. `@notation` maps a generator name to a label and a flag indicating
whether the label already has a superscript. Use the Boolean `latex`
to choose a rendering.

Optional `ladder_basis = (lower, raise, number)` and
`spin_basis = (x, y, z)` settings identify generators for the bosonic
occupation and Pauli transition solvers. Set one only when the generators
satisfy the relations required by the solver. The declarations use
generator symbols in the order expected by each solver.

Use `generators(algebra)` and `adjoints(algebra)` to inspect declared
generator names and adjoint pairs. `product_rules(algebra)`,
`commutation_rules(algebra)`, and `anticommutation_rules(algebra)` expose
tuples of rule templates in lookup order. Each template has a `name` and
`entries`. An entry exposes its operand symbols as `left` and the
right-hand source text as `right`. `derived_operators(algebra)` lists derived
operator names. `family_names(algebra)` and `parameters(algebra)` expose
registered family names and parameter values. Use `operators(space)` to
retrieve generators and derived operators together, `derived_operators(space)`
to retrieve only the derived expressions, and `eigenfamilies(space)` to
retrieve bound families.

The [transmon notebook](../../examples/transmon_from_scratch.ipynb) uses
directed translations, a derived operator, and a charge family together
to calculate a Hamiltonian's action and verify a numerical spectrum.
