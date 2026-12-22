# Define traces and partial traces

When is a trace available, and when can you compute its value? Start with a two-dimensional space where the value can be found by hand. Then trace a symbolic tensor map over one named factor.

## Sum diagonal values in a known basis

The trace of a linear endomorphism in a complete orthonormal basis is the sum of its diagonal values. The identity contributes one for each basis vector. To supply a basis of symbolic points, declare their orthonormality using the selected pairing.

```@example core-traces
using SymbolicQuantumTheory
using LinearAlgebra: tr

C = ComplexField()
H = InnerProductSpace(VectorSpace(:H, C);
                      properties=(FiniteDimensional(C, 2),))
vectors = (Point(H, :e1), Point(H, :e2))
pair = inner_product(H)
equations = Tuple(Equation(pair(v, w), i == j ? 1 : 0)
                  for (i, v) in enumerate(vectors)
                  for (j, w) in enumerate(vectors))
basis_facts = extend(Relations(), equations...)
value = tr(identitymap(H), vectors; relations=basis_facts)
@assert value == 2 # hide
value
```

The result is two. Finite dimensionality establishes that an endomorphism has a trace. A concrete value still needs diagonal data, such as the evaluations used here. Without a basis argument, `tr` can keep the trace symbolic.

## Trace one tensor factor

Form a tensor map on two labelled copies of the same finite-dimensional space. Tracing the right factor returns a linear map on the left factor.

```@example core-traces
A = indexed_tensor(:left => Map(:A, End(H)), :right => Map(:B, End(H)))
reduced = ptrace(A, :right)
@assert tensor_factors(domain(reduced)) == (:left => H,) # hide
tensor_factors(domain(reduced))
```

The result lists just `:left`. The partial trace keeps a map on the untraced factor, even when that map’s numerical entries remain unknown.

**Try tracing both factors.** Predict the result of `ptrace(A, (:left, :right))`. It is the full trace `tr(A)`. If existence is unresolved on an infinite or unspecified space, inspect `domain_conditions` before using the formal trace as a value.

See [tensor factors](tensors.md) for the labels used to select a subsystem.
