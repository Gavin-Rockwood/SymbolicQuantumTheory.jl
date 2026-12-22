# Choose a space and its operations

Two points may live on the same space even when a calculation offers more than one addition law. Start with a space that carries a declared property, then attach two choices of vector structure and select an operation explicitly.

## Record a property

A `Space` gives a point a place to live. A `Property` records a fact you supply about that space. In this example `connected` is just a declaration.

```@example core-spaces
using SymbolicQuantumTheory

connected = Property(:connected)
carrier = Space(:V; properties=(connected,))
point = Point(carrier, :v)
belongs(point, carrier), hasprop(carrier, connected)
```

Both results are `true`. `hasprop` looks for a declaration on the object. Use `satisfies` to ask whether a property follows from the available structures, declarations and relations.

## Choose the vector structure

Each `VectorSpaceStructure` supplies its own operations over a scalar field. Here both structures use real scalars, so their addition maps have the same endpoints. Their names distinguish the two choices.

```@example core-spaces
R = RealField()
ordinary = VectorSpaceStructure(R, :ordinary)
alternate = VectorSpaceStructure(R, :alternate)
V = Space(carrier, (ordinary, alternate))
v, w = Point(V, :v), Point(V, :w)

add = addition(V, ordinary)
other_add = addition(V, alternate)
@assert belongs(add(v, w), V) # hide
@assert satisfies(V, AbelianGroup()) # hide
add == other_add, codomain(add) == codomain(other_add)
```

The first result is `false` and the second is `true`. Sharing an input and output space leaves room for more than one operation.

## Look up the choice

Use `hasstructure(V, VectorSpaceStructure)` to ask whether there is at least one vector structure. Here the answer is true. Calling `structure(V, VectorSpaceStructure)` would ask for a unique answer, and there are two. Passing `ordinary` as a third argument selects that declaration and checks that it belongs to `V`. This matters when a later calculation receives the space from another function.

**Try one choice.** Predict what happens if you construct `Space(carrier, ordinary)` and call `addition` without a selector. The operation is then unambiguous. With two choices, supply the structure at the point where you need it.

See how these operations fit into a [map composition](maps.md).
