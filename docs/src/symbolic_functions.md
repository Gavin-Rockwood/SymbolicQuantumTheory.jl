# Symbolic scalar functions

The package uses Symbolics for scalar expressions, including operator
coefficients. `SpecialFunctions` is a direct dependency and can be imported
normally. The gamma, error, and Bessel functions use existing Symbolics
integrations, so the project does not define competing derivative rules or
reexport their names.

```julia
using SymbolicQuantumTheory
using Symbolics: @variables
import SpecialFunctions

@variables q p
differentiate(SpecialFunctions.gamma(q), q)
# SpecialFunctions.gamma(q) * SpecialFunctions.digamma(q)
```

## Formal delta functions

`DiracDelta(x; measure=ContinuousMeasure(:dx), order=0)` is a formal Dirac
delta of a real scalar expression. A difference is ordinary scalar arithmetic,
so `DiracDelta(q-q)` becomes `DiracDelta(0)` and displays as `δ(0)`. Neither zero
nor any other concrete argument is evaluated pointwise. The measure is stored
in the expression, so deltas with different measures are structurally distinct.

`order` specifies a derivative with respect to the argument. Symbolic
differentiation applies the chain rule and retains the measure. For example,
`differentiate(DiracDelta(q^2-p), q)` gives `2q * DiracDelta(q^2-p; order=1)`.
The expression `DiracDelta(0)` has no dependence on `q`, so differentiating
it with respect to `q` gives zero. That is not a pointwise value for `δ(0)`.
No integration, change of variable, or product rule specific to distributions
is inferred.

`KroneckerDelta(a,b; measure=CountingMeasure(()))` returns `1` for structurally
equal labels and `0` for known unequal numeric labels. Unknown labels keep
a formal Kronecker delta. Counting `Index` arguments infer their measure and
must agree. Differentiation with respect to an unresolved discrete label has no
registered rule.

The existing `delta(a,b,measure)` selects the Kronecker delta for a counting
measure and the Dirac delta of `a-b` for continuous real coordinates. Unsupported
coordinate shapes or extension measures keep the opaque label pair and do not
assume subtraction. Position, momentum, and continuous field commutators keep
their own declared measures.

Package `substitute` rebuilds both through their constructors. Native
`Symbolics.substitute` preserves symbolic delta terms by default. With
`fold=Val(true)`, native substitution also folds a fully concrete Kronecker
delta. Use package `substitute` to reduce an equal pair that is still symbolic.

For introspection, unwrap with `Symbolics.unwrap` and use
`TermInterface.operation` and `TermInterface.arguments`. A Dirac delta's
operation is `DiracDelta`, with ordered arguments `(argument, measure, order)`.
A formal Kronecker delta has operation `KroneckerDelta` and arguments
`(left, right, measure)`.

## Adding package-owned functions

`src/functions/` is the collection for package-owned symbolic scalar
functions. Put a function's constructor and any derivative, rebuild, and
display rules together. Prefer an existing Symbolics integration. For an
ordinary new callable, use `Symbolics.@register_symbolic` and add supported
partial derivatives with `Symbolics.@register_derivative`. For a constructor
that must remain formal even with all-numeric arguments, use `scalarcall` and
declare its result type and scalar shape for Symbolics rebuilds. Add a
`rebuild_custom_scalar` method only if package substitution needs to reapply
constructor semantics. Use head-specific display hooks for special notation.
Test both the symbolic structure and any mathematical rules the function claims.
