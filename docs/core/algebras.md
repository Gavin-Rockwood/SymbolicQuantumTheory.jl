# Define rules for composition and point actions

Suppose a map `s` picks a representative in a space `E` for each point in `B`. A map `π` reads the corresponding point of `B` back. Encode the round trip as a composition rule, and record a concrete example as a point action.

## Declare the round trip and a point action

Choose a point `b` with value two in `B`. The rule `s(b) => e` assigns its representative the value five in `E`. The product rule encodes $\pi\circ s=\mathrm{id}_B$ for every point of `B`.

```@example core-algebras
using SymbolicQuantumTheory

B, E = Space.((:B, :E))
π, s = Map(:π, E, B), Map(:s, B, E)
b, e = concrete_point(B, 2), concrete_point(E, 5)

rules = Algebra(; products=(π ∘ s => identitymap(B),),
                 actions=(s(b) => e, π(e) => b))
@assert simplify(π ∘ s, rules) == identitymap(B) # hide
evaluate(s, b, rules), evaluate(π ∘ s, b, rules)
```

The first result is the chosen representative in `E`. The second is the original `b`. `Algebra` stores these rules separately from the map declarations. Outside that scope, an application such as `s(b)` stays symbolic.

## Read the composition in the other direction

The map `s ∘ π` takes a point of `E` to the chosen representative of the point it reads back. Applying that operation twice gives the same representative as applying it once.

```@example core-algebras
representative = s ∘ π
@assert simplify(representative ∘ representative, rules) == representative # hide
simplify(representative ∘ representative, rules)
```

The middle factors in $(s\circ\pi)\circ(s\circ\pi)$ are $\pi\circ s$. Replace them with the identity on `B` and the remaining factors give $s\circ\pi$.

**Predict the single reverse trip.** Does the same rule reduce `s ∘ π` to the identity on `E`? It leaves that expression unchanged. Two different points of `E` can share one representative.

## When a rule depends on the input

The rule for `s(b)` gives one value. Suppose the representative of every integer $n$ should have value $n+3$. Writing down a separate pair for each integer would never finish.

A `ParametricRule` separates this job into a matcher and a builder. The matcher checks the map and the input, returning a tuple of bindings such as `(2,)` when it recognizes the application. The builder takes those bindings and constructs the result, here a point of `E` with value five. A matcher that returns `nothing` leaves the rule unused. The output still has to belong to the map's codomain.

The quantum [charge shift](../guide/quantum.md) uses the same pattern. Its `@action` declaration binds a charge label and uses that label to construct a new state. See [relations](relations.md) for how to express a local equation or a directed rule.
