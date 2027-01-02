# Algebra-driven simplification

**Joint actions.** The [joint action review](joint_action_simplification.md)
describes how complete products are reduced before composite domain
checks when a formal adjoint has a declared basis action.

Each `QAlgebra` instance prepares local rules for `simplify`. The
[short notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb) applies one
declaration with two different coefficients and checks the result using
`generate_map` and the core algebra.

## First example

Use the [Bell notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/joint_measurement.ipynb) declaration.

~~~julia
q1, q2 = Qubit(:q1), Qubit(:q2)
v = q1.z(0)

simplify(q1.X * v)                        # q1.z(1)
simplify(q1.Z * v)                        # v
simplify(v' * q1.X * v)                   # 0
simplify(q1.X * (v * q2.z(0)))            # q1.z(1) * q2.z(0)
~~~

All four cases use the same procedure for local actions. For `X` the declaration
provides the transition `n ↦ 1 - n`. The instance fixes the operator,
space, pairing and basis family. The call supplies `n`. Once the input
matches, evaluate the transition and validate the resulting label.
The first case needs a ket, the third only its overlap with `v`, and the
last leaves the second system alone. None needs a composite core map.

## What gets prepared

| When | Work |
| --- | --- |
| `@algebra` expansion | Keep the declaration factory, label checks and action callbacks. Preserve the distinction between an eigenvalue and a general action so an eigenvalue can reuse the input ket. |
| `QAlgebra` construction | Resolve the instance's space, coefficient captures and operator declarations. Validate rules once, retaining the quantum information alongside the existing core rules. |
| `simplify` | Select the instance for each system. Match the actual operands, check label-dependent facts and scoped premises, then apply the first admissible rule in the existing order. |
| `generate_map` and `interpret` | Construct the formal map on request or evaluate a complete scalar path. Preserve the existing API and the independently usable `.core` algebra. |

[Compilation](../../src/quantum/formalisms/canonical/algebras/rules.jl) checks the system,
lowers rules with a formal map representation to `Algebra` and validates
formal adjoint pairs. A declared action such as `a' * fock(n)` can be
known on the Fock basis while the full-space adjoint lacks boundedness
evidence. In that case the action stays in the quantum algebra. The
same applies to `@eigen N => n` when `N = a' * a`.

For example, take `DerivedBoson` from the [oscillator notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/harmonic_oscillator.ipynb)
with an explicit raising action for `a'`. A polynomial made from sums
and products of these operators can be simplified before choosing any
state or cutoff.

~~~julia
b1, b2 = DerivedBoson(:b1), DerivedBoson(:b2)
x1 = b1.a' - b1.a
x2 = b2.a' - b2.a
H = power_series(cos(x1); order=2) + 2 * x1 * (3 * x2)
simplify(H)           # combine the two coupling coefficients
simplify(expand(H))   # distribute first, then simplify each ordered term
~~~

For a nonnegative integer exponent, [operator powers](../../src/quantum/formalisms/canonical/operator_functions/power.jl)
use the same ordered factors as repeated multiplication. For example,
`(b1.a' * b1.a)^2` preserves the middle `b1.a * b1.a'` pair so the
commutator can contribute during normal ordering. The zeroth power is
the identity on all the operator's systems. If `n` is a Symbolics variable,
`b1.a^n` holds both the base and the exponent. Substituting `n => 2`
then gives the same product as `b1.a * b1.a`.

The binding for each system determines which adjoints it supports.
A declaration for the product `a' * a` alone cannot justify using
`a'` separately. Replacements must preserve endpoints and pending
domain conditions. Explicit map generation still checks boundedness.

Both hand-built and macro-generated algebras go through this pass.
Rebuilding with a new space or coefficient override prepares a fresh
instance. A declaration without a fixed space keeps any checks that need
the operand's space.

[Trace declarations](traces.md#declaring-trace-values) are local to the
same algebra instance. Only the trace evaluator matches them against the
whole operand. For example, `@trace Z = 0` supplies no rule for replacing
`Z` in an ordinary product or inside a ket action.

The private `PreparedQuantumRules` stores ordered tuples alongside the
public declarations. `BasisActionRule` records whether the operator can
act directly on [the declared family](../../src/quantum/formalisms/canonical/states/families.jl).
This includes checking the pairing and the operator's domain. An
`@eigen` callback returns the coefficient and reuses the input ket.
For fixed rules, `PreparedQuantumRule` retains the typed replacement,
premises and match width. For ordinary unconditional map expressions
it also records whether the replacement preserves domain conditions
and guarantees. A change to the defining operands or local relations
forces a fresh check, even when the two expressions compare equal.
The prepared data do not participate in algebra identity or hashing.

For a general family, preparing an action adds no overlap rule.
Normalization supplies the diagonal entries of the Gram matrix.
Orthonormality additionally determines the entries between distinct
labels. `SpectralOverlapRule` checks for a shared self-adjoint
operator with provably different eigenvalues. A degenerate pair
still needs a separate overlap law.

[Cross-basis overlaps](../../src/quantum/formalisms/canonical/states/overlap_rules.jl) match a bra and ket
from two specified families. One table supplies both directions by
conjugation. The same rule applies to the corresponding inner product
of evaluated vectors. A missing entry leaves the overlap open. Ket
actions and ordinary simplification preserve the chosen basis unless
an action explicitly changes it.

## One local rule application

1. Select the system's bound algebra. Match the operator, family and
   actual ket, including its signature, pairing and extra guarantees.
   Equal printed names or mathematical equality alone cannot select a rule.
2. Check the actual labels and the current `Relations`. A zero ladder
   coefficient ends the transition before constructing an out-of-range
   target. For `J₊ * jm(j,j)` this produces a zero ket on the original
   system. For a closed overlap it can contribute scalar zero.
3. Return a coefficient and local ket for a supported action. An
   eigenvalue uses the same ket. A known basis overlap returns a scalar.
   Distinguish a proved zero from an unresolved overlap. Preserve the
   pairing and conjugate the coefficient when applying an action to a bra.
4. When an action yields a general expression or needs more evidence,
   pass the computed candidate to the existing
   [checked replacement logic](../../src/quantum/formalisms/canonical/simplification/rules.jl).
   Avoid invoking the same callback twice. A failed match may try the next
   rule. An unresolved earlier candidate must receive its ordinary checks
   before a later rule can win.

The direct ket path accepts a primitive operator acting on a family ket
with a concrete coefficient and no scoped facts. For a joint ket, each
system can contribute a ket or one operator acting on a ket. At most one
action can supply a nonunit coefficient, and a zero transition in a
joint product goes through the checked path. Longer products, conflicting
rule priorities, restricted domains, changed signatures and unresolved
symbolic coefficients retain the general checks. Both paths share the
results of basis callbacks for the same rule and exact labels within
one call.

## Implementation order

### 1. Prepare and share basis rules

- [x] Capture the examples above as regression tests. Compare them with
  the current checked path and, for declared actions, evaluate the same
  operator on the vector with `q1.core`.
- [x] Prepare invariant basis and operator facts during instance creation.
  Reuse them first in [scalar contraction](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl).
  Move the direct action and overlap logic into shared local functions.
- [x] Use the same functions for a single operator acting on a ket.
  Check both `simplify(expr)` and `simplify(expr, algebra)`. Profile the
  examples to confirm they avoid composing and reinterpreting local maps.

### 2. Reduce ordered products on QExpr

- [x] Reuse the checked replacements for fixed actions, products and
  commutators. Preserve formal adjoints, declaration order, whole matches
  and contiguous matches. Keep commutators first, then rightmost actions,
  scalar relations, product and coefficient reductions, then product rules.
- [x] Validate the surrounding product using its endpoints and any
  remaining domain or property obligations. Keep the checked path whenever
  the local rule cannot establish that the replacement is valid in context.
- [x] Test symbolic angular momentum with both labels free, charge shifts,
  conditional rules, competing reductions and noncommuting products.

### 3. Consolidate the callers

- [x] Have [joint simplification](../../src/quantum/formalisms/canonical/simplification/joint.jl)
  group disjoint factors by system and call the same local reducer. Preserve
  factor order within each system. Keep endpoint tracking in `QExpr`.
- [x] Keep scalar contraction as a way to accumulate weighted overlaps
  without constructing intermediate expressions. Remove duplicate checks
  and rule selection once the shared implementation covers them. Keep all
  cross terms of an entangled sum.
- [x] Keep cycle detection, `max_steps` and per-call reuse of repeated
  reductions. Charge cached rewrites against the same budget. Keep result
  caches local to the call so scoped facts and coefficients cannot leak.
  Keep `squared_norm` and `expectation` as short products passed to `simplify`.

## Verification

Run the existing [test suite](../../test/runtests.jl) at each stage.
Compare results, endpoint roles, conditions, retained bindings and errors.
Exercise an unresolved overlap before, during and after a scoped equation,
and repeat a calculation with an overridden coefficient on the same
space. Check invalid labels, decorated kets, typed zeros and step limits.
Use the existing notebooks to verify that no new syntax is needed.

Run `julia --project=. benchmark/joint_measurement.jl` after warm-up.
The Julia 1.13.2 baseline for all four calls was **466,368 bytes in
8,331 allocations**, with a median of **0.766 ms** over three samples.
The exact answers are `(1, 0, 1, -1)`. Compare allocations and timing on
the same machine. Measure instance construction separately, and include
a local ket action, a joint ket action and a symbolic ladder action so
the Bell calculation cannot hide regressions in other paths.

The [expanded benchmark](../../benchmark/joint_measurement.jl) measured
these cumulative allocations in bytes on the same Julia version. Each row
is the median of three samples after warm-up.

| Calculation | Before | After |
| --- | ---: | ---: |
| Construct one qubit instance | 2,506,928 | 1,518,576 |
| Local flip | 529,216 | 8,928 |
| Local eigenvalue action | 1,131,904 | 9,344 |
| Flip inside an overlap | 23,312 | 23,824 |
| Flip one qubit in a joint state | 1,104,000 | 23,888 |
| Symbolic raising action with free `j` and `m` | 1,724,480 | 1,302,448 |
| Four Bell scalars together | 466,368 | 447,904 |

The largest savings came from skipping composite map construction for
ket actions. Scalar contraction already handled simple basis transitions
directly. The isolated overlap allocated 512 more bytes, while the full
Bell calculation used fewer bytes and went from 8,331 to 7,517 allocations.

With [named basis identity](state_families.md#identity-and-compatibility),
the four Bell scalars still give `(1, 0, 1, -1)`. They now allocate
459,808 bytes in 7,877 allocations, an increase of 11,904 bytes over the
prepared-rule result above. The separate two-basis case applies `Z` to
both `z(0)` and `x(0)` and allocates 25,360 bytes in total.

After adding general and spectral families, the same four calls
allocate 463,104 bytes in 7,889 allocations, up 0.7% in bytes from
the named-basis measurement. The two-basis case allocates 26,736
bytes. A single complete basis already determines all its concrete
overlaps, so it skips the extra spectral comparison.
