# Spaces, maps, and local reasoning

[Documentation home](../README.md)

A `Space` identifies the domain or codomain of a map. A `Point` lives in a space. Calling a symbolic map builds a point in its codomain, and `g ∘ f` applies `f` before `g`.

```julia
using SymbolicQuantumTheory

X, Y, Z = Space.((:X, :Y, :Z))
x = Point(X, :x)
f = Map(:f, X, Y)
g = Map(:g, Y, Z)
h = g ∘ f
@assert belongs(h(x), Z)
```

Use `Property` for a declaration attached to an object and `hasprop` to look up the declaration. Use `satisfies` to check a property with the available rules and relations. A space may carry several structures, including competing structures of one kind. Pass the desired structure when the calculation depends on that choice.

## Local relations and domain checks

`Relations()` starts a scope for equations and assumptions. `extend` returns a new scope. For example, evaluation records a membership requirement when the argument belongs to a different declared space.

```julia
y = Point(Y, :y)
application = f(y)
membership = Assumption(y, Membership(X))
scope = extend(Relations(), membership)

@assert domain_conditions(application) == (membership,)
@assert isempty(domain_conditions(application, scope))
```

An `Equation` can justify `substitute`, which returns the substituted expression and its updated relation scope. For a directed rule, use `rewrite_once`. A SymbolicUtils rule can also be applied to suitable typed expressions with `symbolic_rewrite_once` and an optional premise.

## Cartesian products and pullbacks

`X × Y` groups factors in order. A product point can be passed to a map or projected onto a selected factor. The pullback of two maps with a common target restricts pairs to those with equal images there.

```julia
xy = productpoint(x, Point(Y, :y))
@assert projection(X × Y, 1)(xy) === x

from_x = Map(:a, X, Z)
from_y = Map(:b, Y, Z)
compatible_pairs = pullback(from_x, from_y)
```

## Linear and inner product spaces

Use `VectorSpace` with a scalar field. `Hom(V, W)` is a space of linear maps. Linearity acts over a specified field, which matters when, for example, a map on a complex vector space is only real-linear.

```julia
R = RealField()
V, W = VectorSpace(:V, R), VectorSpace(:W, R)
v, w = Point(V, :v), Point(V, :w)
T = Map(:T, Hom(V, W))
add = addition(V)

@assert domain(add) == V × V
@assert codomain(add) == V
@assert (T ∘ add)(v, w) == T(v) + T(w)
```

An inner product conjugates scalars in the first slot and is linear in the second slot. Completeness in its induced metric supplies the Hilbert space condition. Bounded maps have operator bounds, and an adjoint reverses the source and target where the selected pairings and domain permit it.

- [Structure selection](../../examples/structure_selection.ipynb) chooses among several structures on one space.
- [Local equations](../../examples/local_relations.ipynb) and [typed SymbolicUtils rules](../../examples/symbolic_rules.ipynb) apply rules with premises.
- [Pullbacks](../../examples/pullbacks.ipynb) discharges a symbolic compatibility condition with an equation.
- [Inner products](../../examples/inner_products.ipynb) checks scalar rules and completeness.
- [Bounded maps and adjoints](../../examples/bounded_maps_and_adjoints.ipynb) checks a composite bound and the adjoint of a composition. [Restricted adjoints](../../examples/restricted_adjoints.ipynb) shows how a pending domain check is handled.

Next, build [quantum expressions and algebras](quantum.md).
