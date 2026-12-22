# Work with vector spaces and linear maps

When can you apply a map to a sum one summand at a time? A linear map carries that rule as part of its declared map space. The scalar field specifies which coefficients the rule covers.

## Declare the linear map space

Here `Hom(V, W)` identifies the space of linear maps from `V` to `W` over their shared real scalar field. `Point` supplies symbolic vectors.

```@example core-linear
using SymbolicQuantumTheory

R = RealField()
V, W = VectorSpace(:V, R), VectorSpace(:W, R)
v, w = Point(V, :v), Point(V, :w)
T = Map(:T, Hom(V, W))

result = T(2v + w)
@assert result == 2T(v) + T(w) # hide
result
```

Julia writes the result as the sum of two images, with coefficient two on the first. The declaration supplies the law $T(2v+w)=2T(v)+T(w)$ while the images $T(v)$ and $T(w)$ remain symbolic.

## Build an operation as a map

Vector addition itself has domain `V × V` and codomain `V`. Compose it with `T` to express adding inputs before applying the map.

```@example core-linear
add = addition(V)
add_then_map = T ∘ add
@assert add_then_map(v, w) == T(v) + T(w) # hide
add_then_map(v, w)
```

Both inputs are carried forward to the codomain of `T`. The other operations on vectors also have explicit maps. For example, `scalar_multiplication(V)` takes a scalar and a vector to their product, while `additive_inverse(V)` takes a vector to its negative.

**Remove the linear structure from the map declaration.** Predict what `Map(:T, V, W)(v + w)` can conclude. It keeps the application symbolic because that signature only supplies endpoints. On complex spaces, the distinction between real and complex linearity likewise determines whether you can move $i$ through a map.

## Which scalars can move outside?

Consider complex conjugation on a complex vector space. A real factor can move through conjugation unchanged. The factor $i$ would pick up a minus sign. Declare just the real linearity and compare the two images.

```@example core-linear
K = ComplexField()
U = VectorSpace(:U, K)
u = Point(U, :u)
conjugation = Map(:conj, U, U; properties=(Linear(R),))

real_scaled = conjugation(2 * u)
imaginary_scaled = conjugation(im * u)
@assert real_scaled == 2 * conjugation(u) # hide
@assert imaginary_scaled != im * conjugation(u) # hide
@assert islinear(conjugation, R) && !islinear(conjugation, K) # hide

(; real_scaled, imaginary_scaled)
```

The real coefficient appears outside the map. The imaginary coefficient stays inside because the declaration gives no rule for conjugating a complex scalar. The name `:conj` is only a label. Use `scalar_field(U)` to inspect the field of the space and `islinear` to check the map over a particular field.

Read about [inner products](adjoints.md) for an example where the two slots obey different scalar rules.
