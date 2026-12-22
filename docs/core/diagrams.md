# Read map diagrams and inspect structure

A map composition is easier to read when the intermediate space is visible. Draw the path first, then follow a concrete point through it or compare it with another path.

## Trace an input through a path

This path squares an input and doubles the square. The top of the diagram shows the spaces and maps. The point trace below shows how the input two becomes four and then eight.

```@example core-diagrams
using SymbolicQuantumTheory

X, Y, Z = Space.((:X, :Y, :Z))
square = concrete_map(abs2, X, Y)
double = concrete_map(n -> 2n, Y, Z)
input = concrete_point(X, 2)
trace = diagram(double ∘ square, input)
@assert trace.points == (input, concrete_point(Y, 4), concrete_point(Z, 8)) # hide
trace
```

Without the second argument, `diagram` shows the path without an input trace. See [map composition](maps.md) for the endpoint check behind these arrows.

## Compare two paths

Two paths with the same endpoints can still leave an open equality. Create a second route and see what changes when you add an equation to the scope.

```@example core-diagrams
W = Space(:W)
path = double ∘ square
alternate = Map(:k, W, Z) ∘ Map(:b, X, W)
unresolved = diagram(path, alternate)
scope = Relations(; equations=(Equation(path, alternate),))
claimed = diagram(path, alternate; relations=scope)
@assert unresolved.status === :open && claimed.status === :assumed # hide
unresolved.status, claimed.status
```

The labels distinguish what the diagram knows without more evidence from an equality you supplied. Use [relations](relations.md) to track that evidence.

**Inspect the construction.** Predict how much of the composition `structure_diagram(path; depth=1, backend=:outline)` exposes. Compare it with the full outline.

```@example core-diagrams
structure_diagram(path; depth=:full, backend=:outline)
```

The path diagram follows the order of application. The structure diagram exposes the objects that define the composite, with `depth` controlling how far it descends.

## Choose a display for the reader

| Reader's question | View |
| --- | --- |
| Where does the map start and end? | Display `path` itself for its signature. |
| What happens to a specific point? | Use `diagram(path, input)` to see the intermediate images. |
| What is the map made of? | Start with `structure_diagram(path; depth=1)` and increase the depth only where needed. |

To embed the structure graph in a Markdown document that supports Mermaid, obtain its source with `mermaid(structure_diagram(path; depth=1))`. For a LaTeX document, `tikz(diagram(path))` gives the path as TikZ source. The text outline above works in a terminal with neither renderer.
