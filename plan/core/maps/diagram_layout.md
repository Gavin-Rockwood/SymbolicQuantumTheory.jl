# Notebook diagram layout

The original full-depth display stacked nine centered lines under a single
arrow. The [structure notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/diagram_structure.ipynb)
should let the reader distinguish the map type, its spaces and their
operations at a glance.

## Separate map display from diagram requests

Give map paths and structure diagrams separate entry points.
`generate_map(expr)` continues to return an ordinary `Map`. A map
constructed directly and one generated from a quantum expression use
the same display method. A `QExpr` keeps its existing quantum notation.

For `q1 = Charge(:q1)`, let `N = generate_map(q1.N)`. Displaying `N`
in a notebook should give one mathematical signature.

$$
N\colon\mathcal H_{\mathrm{q1}}\longrightarrow\mathcal H_{\mathrm{q1}}
$$

The distinction is clearest for a composite `h = g ∘ f`.

| Request | Proposed result |
| --- | --- |
| `h` | $g\circ f\colon X\to Z$ |
| `diagram(h)` | $X\xrightarrow{f}Y\xrightarrow{g}Z$ |
| `structure_diagram(h)` | The composite's map space, its factors and their shared intermediate space $Y$ |

The signature uses the actual domain and codomain, including any
restricted domain. Only the path view expands the arrows in application
order. Keep point traces, comparisons and law squares on `diagram`.

## Structure of the charge operator

`structure_diagram(N)` starts with the operator and its map space.
The domain and codomain refer to the same Hilbert space, so the
structure view expands it once.

$$
N\in\operatorname{End}_{\mathbb C}(\mathcal H_{\mathrm{q1}})
$$

**What is this space?** The following Mermaid sketch shows how the
structures fit together. Lines group the parts of an object.

~~~mermaid
flowchart LR
    N["N · linear endomorphism"] ---|domain and codomain| H
    H["ℋ · Hilbert space for q1"] --- V["V · vector space over ℂ"]
    H --- I["Standard inner product"]
    H --- C["Complete in the induced metric"]
    V --- X["X · underlying set"]
    V --- O["Addition, scalar multiplication and zero"]
~~~

**Which operations are available?** At full depth, group signatures
under the structure that supplies them. Here $H$, $V$ and $X$ refer
to the three layers of the same system.

| Layer | Operation | Signature |
| --- | --- | --- |
| $H$ | Inner product | $\langle\cdot,\cdot\rangle:H\times H\to\mathbb C$ |
| $V$ | Addition | $+:V\times V\to V$ |
| $V$ | Scalar multiplication | $\mu:\mathbb C\times V\to V$ |
| $V$ | Zero vector | $0\in V$ |

Keep pending domain conditions visible even at the shallowest depth.
The plain outline should preserve every requested signature in a static
export.

## Choose the layout before the renderer

| Question | Proposed view |
| --- | --- |
| Where does the map go? | A path in application order, with a second row only for point images. |
| What is the map's type? | One membership formula beside or directly under the path. |
| How is a space built? | A branching structure diagram with one entry per distinct space. |
| Why do two paths agree? | A commuting square or parallel paths with the existing equation and evidence status. |

### API and compatibility

* `structure_diagram(x; depth=2, properties=false, relations=Relations(), backend=:mermaid)`
  inspects a map, a space, a point or a canonical expression. The last
  case delegates to `generate_map` in the same scope. A point starts at
  its membership in its distinguished space. A space starts at its own
  construction. Neither requires a dummy map.
* Depth 0 shows the root. Depth 1 adds the map type and immediate
  relationships. Depth 2 shows the next layer, including the structure
  of a map's endpoints. Larger integers extend the traversal.
  `depth=:full` follows all supported layers and groups operation
  signatures by owner. Treat scalar fields as leaves. For a sum,
  label each summand by its position. For composition, number
  factors in the order they act on the input.
* `properties=true` includes guarantees established in the supplied
  scope. Retain the distinction between a positive guarantee, an
  unresolved condition and a contradiction. Reject invalid options.
* `mermaid(view)` exports source. `backend=:outline` requests a
  readable hierarchy explicitly. Keep the existing `diagram` options
  available for compatibility, including explicit TikZ export.

Use structural identity for sharing descriptions and path position for
placing vertices. Two transmons must retain separate system labels even
when they share a declaration. An algebraic tensor product of Hilbert
spaces must retain its algebraic type. Avoid introducing completeness
through the layout.

## Implementation order

1. Make rich map display format the original expression and its two
   endpoints directly. Test that composition stays in written order,
   while an explicit path retains every intermediate position.
2. Build a separate structure view with an ordered collection of
   labelled nodes and relationships. Walk outward from the root in
   layers. Use the existing structure and property queries, retain
   tensor keys, record both pullback maps, and give composite factors
   their application positions. Share repeated endpoints and guard
   against recursive expansion. Keep pending requirements with the
   affected object. Derive no new mathematical declarations.
3. Render the same view as a Mermaid graph and an indented outline.
   Use stable generated node IDs, escaped labels and undirected links
   to distinguish structural relationships from map arrows. Include
   clear role labels even when an object occurs more than once.
4. Expose native `text/vnd.mermaid` alongside `text/plain`. Register
   the additional output format when IJulia is present without making
   IJulia a required dependency. Avoid JavaScript, downloads and raw
   Markdown fences in ordinary Julia output. Use the outline in
   viewers that cannot draw the graph. Keep `diagram` on MathJax and
   TikZ-cd.

## Acceptance checks

* Compare a charge endomorphism, composite, repeated factor, two
  independent transmons, point, restricted operator and pullback.
  Verify sharing, depth, order, scope isolation and escaped user names.
* Run the examples in fresh Julia kernels. Inspect the saved MIME
  bundles and visually check the rendered Mermaid graph for the
  charge example and a branching example. Check a narrow viewport
  and HTML export for a readable graph or outline. Verify the
  existing plain, MathJax and TikZ outputs still work.
* Run the full test suite and ambiguity check. Update the example
  index, README and implementation status after verification.

[Display conventions](../../00_overview.md#diagrams-in-the-notes-documentation-and-package) · [Implementation plan](../../implementation.md#map-diagrams)
