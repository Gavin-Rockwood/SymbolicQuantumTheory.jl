# Identify tensor factors and apply a local map

If two subsystems have the same vector space, a map’s source alone cannot tell you which subsystem should change. Give each tensor factor a label, then select the target factor explicitly.

## Label two copies of a space

Let `V` describe either subsystem. Write a simple tensor of two symbolic vectors with the same labels as the state space.

```@example core-tensors
using SymbolicQuantumTheory

V = VectorSpace(:V, ComplexField())
T = indexed_tensor(:left => V, :right => V)
v, w = Point(V, :v), Point(V, :w)
state = indexed_tensor(:left => v, :right => w)
@assert belongs(state, T) # hide
tensor_factors(T)
```

Both factors are `V`. Their keys, `:left` and `:right`, tell them apart. Unlabelled tensors can instead use positional indexing where the order is fixed. The factors must have compatible scalar fields.

## Use the identity on the other factor

A local map `A` acts on `V`. Embedding it on the left means applying it to the left vector and applying the identity to the right vector.

```@example core-tensors
A = Map(:A, End(V))
left_action = embed(A, T, :left)
changed = left_action(state)
@assert changed == indexed_tensor(:left => A(v), :right => w) # hide
changed
```

The result contains `A(v)` on the left and the original `w` on the right.

**Try the other slot.** Predict the output of `embed(A, T, :right)(state)`, then check it.

```@example core-tensors
changed_right = embed(A, T, :right)(state)
@assert changed_right == indexed_tensor(:left => v, :right => A(w)) # hide
changed_right
```

Only the labelled factor changes. The rule extends linearly to sums of simple tensors.

## When should a factor be visible?

For a positional product, `V ⊗ V` fixes the order of the factors. The multilinear map `tensor_map(V ⊗ V)` takes a pair of vectors to their simple tensor. With labels, the keys carry the correspondence instead. This is why `embed` needs the key even when both spaces are identical.

There is one useful special case. A map that creates a vector takes a scalar as input. Combining two such maps should accept a single scalar and produce a pair of tensor factors. The low-level constructor `tensor_unit_map` can omit scalar-field slots from the exposed endpoints. If every input is omitted, the domain is the field itself. A vector-space slot cannot be discarded this way.

See [two transmons](../examples/two-transmons.md) for a local operator on a joint state, or [trace one tensor factor](traces.md) to remove a subsystem from an endomorphism.
