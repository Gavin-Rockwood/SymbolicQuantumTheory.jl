# Construct products and pullbacks

A pair can have two independent coordinates, or the coordinates can be required to agree after applying two maps. Cartesian products describe the first situation. A pullback describes the second.

## Read an ordered pair

Start with two copies of the same space `R`. The order of the coordinates matters even though both factors are `R`.

```@example core-products
using SymbolicQuantumTheory

R = Space(:R)
two, four = concrete_point(R, 2), concrete_point(R, 4)
pair_space = R × R
point = productpoint(two, four)
@assert belongs(point, pair_space) # hide
projection(pair_space, 1)(point), projection(pair_space, 2)(point)
```

The two projections return `2` and `4` in that order. In general `X × Y` keeps the factor order, and `projection` selects a factor by position. Use `productspace(X, Y, Z)` to list three factors at once.

## Restrict the pairs

Let the first coordinate be squared and let the second coordinate pass through the identity. The pullback keeps precisely the pairs $(x,y)$ satisfying $x^2=y$.

```@example core-products
square = concrete_map(abs2, R, R)
parabola = pullback(square, identitymap(R))
@assert belongs(point, parabola) # hide
on_curve = pullback_point(parabola, two, four)
projection(parabola, 2)(on_curve)
```

This projection returns `4` again. The new information is that `pullback_point` checks the compatibility of the coordinates. With symbolic maps, an [equation in a local scope](relations.md) may be needed to establish compatibility.

**Try the coordinates in reverse.** The pair $(4,2)$ is still in the Cartesian product. What happens in the pullback?

```@example core-products
reversed_pair = productpoint(four, two)
belongs(reversed_pair, pair_space), belongs(reversed_pair, parabola)
```

The second result is `false` because $4^2=16$. A pullback retains all the coordinate information and adds a condition on the images. For linear systems and local operations, see [tensor products](tensors.md).

The same construction works for a whole family of points. If two maps $a,b$ share a domain and $a(x)^2=b(x)$ throughout that domain, `pullback_pair` builds a map into the parabola. The compatibility check is now an equality of maps. For a plain product, `pairing` combines two maps with a shared domain and `simplify_projection` recovers a component after projection.
