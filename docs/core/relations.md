# Use equations and check domain requirements

A recipe may require a point to belong to a certain space before it can be used. If that membership is still open, the application can stay symbolic and record what needs to be checked.

## Discharge a pending condition

Here `f` accepts points in `X`, while `y` was declared in `Y`. The declarations alone leave open whether `y` also belongs to `X`.

```@example core-relations
using SymbolicQuantumTheory

X, Y = Space.((:X, :Y))
f = Map(:f, X, Y)
y = Point(Y, :y)
image = f(y)
membership = Assumption(y, Membership(X))
@assert domain_conditions(image) == (membership,) # hide
domain_conditions(image)
```

Supply that fact in a local `Relations` scope. `extend` returns a new scope, so the unchanged application still carries its requirement outside that scope.

Use `domain_requirements(image)` to see all the requirements built into the expression. Use `domain_conditions(image, scope)` to find which ones still need evidence in this calculation.

```@example core-relations
scope = extend(Relations(), membership)
domain_conditions(image, scope), domain_conditions(image)
```

The first tuple is empty. The result of `condition_status(membership, scope)` is `Established`. In an empty scope it is `Unresolved`, so evaluation can keep the application with a pending condition. If you supply `Not(Membership(X))` instead, the requirement is `Contradicted` and evaluation rejects the application.

## Use an equation inside a composition

Suppose `g ∘ f` recovers every point of `X`. The equation below compares maps with the same endpoints. The four-argument `substitute` uses it to replace the composite in the point expression.

```@example core-relations
g = Map(:g, Y, X)
x = Point(X, :x)
round_trip = g ∘ f
identity_X = identitymap(X)
inverse_scope = extend(Relations(), Equation(round_trip, identity_X))
recovered, updated_scope = substitute(round_trip(x), round_trip, identity_X, inverse_scope)
@assert recovered == x # hide
recovered
```

To ask whether the equality holds before making a substitution, use `condition_status(Assumption(round_trip, EqualTo(identity_X)), inverse_scope)`. This checks the equality in the supplied scope and leaves the point expression alone.

**Predict another trip.** The same equation gives no rule for `f ∘ g` on `Y`. Give that composite its own equation if the mathematics establishes it. Use `RewriteRule` with `rewrite_once` when the direction of a rewrite is part of the rule. For typed pattern rules, `symbolic_rewrite_once` also accepts a premise.

## When can a denominator cancel?

At every nonzero value of $a$, the ratio $a/a$ is one. The original ratio is undefined at zero. Construct it with `guarded_divide` to keep that condition visible while you decide which values are allowed.

```@example core-relations
using Symbolics: @variables

@variables a
quotient = guarded_divide(a, a)
nonzero = Assumption(a, Nonzero())
with_nonzero = extend(Relations(), nonzero)
reduced = guarded_divide(quotient, with_nonzero)

@assert quotient isa ScalarQuotient # hide
@assert domain_conditions(quotient) == (nonzero,) # hide
@assert reduced == 1 # hide

(; quotient, denominator_status=condition_status(nonzero, Relations()),
   reduced_with_premise=reduced)
```

The first result is a `ScalarQuotient` with a pending condition. The last is one. The original quotient still carries the condition outside the local scope.

## Why positivity helps with roots

Nonzero values suffice for division. Taking a real square root adds a sign condition. Suppose two energy scales $E_C$ and $E_J$ are positive, and write $r=2E_C/E_J$. Then $2E_C/\sqrt r=E_J\sqrt r$. Each term contributes $\sqrt{2E_C E_J}$.

```@example core-relations
@variables EC1 EJ1
facts = Relations(positive=(EC1, EJ1))
r = 2EC1 / EJ1
gap = 2EC1 / sqrt(r) + EJ1 * sqrt(r) - EC1
reduced_gap = simplify(gap, facts)
@assert isequal(reduced_gap, sqrt(8EC1 * EJ1) - EC1) # hide
reduced_gap
```

The two equal roots give $\sqrt{8E_C E_J}$. Try the same expression with `Relations()`. Without the sign information, replacing $E_J\sqrt r$ by a positive square root could reverse its sign when both energies are negative. The same issue arises with fourth roots. For real $x$, $(x^4)^{1/4}=|x|$, and a positive $x$ lets the reducer return $x$.

See [composition rules and actions](algebras.md) to reuse identities and point evaluations.
