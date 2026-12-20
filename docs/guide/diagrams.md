# Diagrams

[Documentation home](../README.md)

Use `diagram` to see the path of a map composition. Pass a point to trace its successive images along the path. Evaluate any of the diagram expressions separately to display it in a notebook.

```julia
using SymbolicQuantumTheory

X, Y, Z = Space.((:X, :Y, :Z))
f = Map(:f, X, Y)
g = Map(:g, Y, Z)
h = g ∘ f
x = Point(X, :x)

diagram(h)
diagram(h, x)
```

In the path below, the vertices are spaces and the arrow labels are the maps. The lower line follows a concrete input. Here `square(2) = 4` and `double(4) = 8`, so `(double ∘ square)(2) = 8`.

$$
\begin{aligned}
X &\xrightarrow{\mathrm{square}} Y \xrightarrow{\mathrm{double}} Z \\
2 &\longmapsto 4 \longmapsto 8
\end{aligned}
$$

```julia
square = concrete_map(abs2, X, Y)
double = concrete_map(n -> 2n, Y, Z)
input = concrete_point(X, 2)

@assert square(input) == concrete_point(Y, 4)
trace = diagram(double ∘ square, input)
@assert trace.points == (input, concrete_point(Y, 4), concrete_point(Z, 8))
trace
```

Pass two paths with common endpoints to compare them. Supply `relations` when the equality of the paths follows from a local equation.

```julia
W = Space(:W)
alternate = Map(:k, W, Z) ∘ Map(:b, X, W)
scope = Relations(; equations=(Equation(h, alternate),))
diagram(h, alternate; relations=scope)
```

Use `structure_diagram` to inspect how an object is built. Set `depth` to bound the inspection or pass `:full` to expand it. The outline backend gives a text view.

```julia
structure_diagram(h; depth=:full, backend=:outline)
```

- [Map diagrams](../../examples/map_diagrams.ipynb) traces point images and compares two paths.
- [Map and space structure](../../examples/diagram_structure.ipynb) includes the optional TikZ backend.
- [Structure graphs](../../examples/structure_graphs.ipynb) shows shared spaces in a pullback and independent systems in a joint operator.
