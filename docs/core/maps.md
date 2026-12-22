# Evaluate and compose maps

Suppose a calculation squares an input and then doubles the result. A map’s endpoints tell you whether the two steps can be composed. The point records where you are along the way.

## Follow a point through two maps

The spaces `X`, `Y` and `Z` label the input, intermediate and output stages. A `concrete_map` can run a Julia function on a compatible concrete point.

```@example core-maps
using SymbolicQuantumTheory

X, Y, Z = Space.((:X, :Y, :Z))
square = concrete_map(abs2, X, Y)
double = concrete_map(n -> 2n, Y, Z)
two = concrete_point(X, 2)

combined = double ∘ square
answer = evaluate(combined, two, Algebra())
@assert domain(combined) == X && codomain(combined) == Z # hide
@assert answer == concrete_point(Z, 8) # hide
square(two), answer
```

The first point has value `4` in `Y`. The combined map returns `8` in `Z`. Read `double ∘ square` from right to left. The codomain of `square` meets the domain of `double`.

Calling a composite as `combined(two)` records the application. Here `evaluate` walks the composition and runs each concrete step. The empty `Algebra()` supplies no extra [composition or action rules](algebras.md).

## Keep an unknown input symbolic

A named `Point` announces its space without supplying a number. Calling the same map builds a symbolic image.

```@example core-maps
x = Point(X, :x)
image = combined(x)
@assert belongs(image, Z) # hide
image
```

The result still belongs to `Z`. Its value depends on the unknown `x`. Use `Map(:f, X, Y)` when the map itself is symbolic as well.

Maps can themselves be inputs. The space `Maps(X, Z)` contains maps with the same endpoints as `combined`. For example, `Map(:score, Maps(X, Z), Y)` takes a whole map as its argument, so you can write `score(combined)` after binding that declaration to `score`.

**Predict the reverse.** Can you form `square ∘ double` with the same declarations? The output of the first step would be in `Z`, but `square` requires `X`. Julia reports a dimension mismatch at composition.

## What else does the map promise?

Consider two symbolic maps with the same name and endpoints. A `Signature` can record which input slots are linear over a particular field. In this example `R` is a symbolic label for the field. The tuple `(1,)` selects the first input.

```@example core-maps
R = Space(:R)
ordinary = Map(:t, X, Y)
linear_slot = Signature((X,); field=R, linear=(1,))
marked = Map(:t, X, Y; signature=linear_slot)

@assert ordinary.signature.spaces == (X,) # hide
@assert isempty(ordinary.signature.linear) # hide
@assert marked.signature == linear_slot # hide
@assert ordinary != marked # hide
@assert (identitymap(Y) ∘ marked).signature == linear_slot # hide

(; field=marked.signature.field, linear=marked.signature.linear)
```

The marked map retains that signature when followed by the identity. Knowing the endpoints alone would give no information about how the map treats a sum. For a calculation using an actual vector space, see [linear maps](linear.md).

Other properties describe the whole map. For example, declaring `Injective()` on both maps in a composition lets `satisfies` infer that the composite is injective. The square function on all real numbers would fail this test because two and minus two have the same image.

Next, see how [relations](relations.md) record information about a point whose membership is uncertain, or [draw the path](diagrams.md).
