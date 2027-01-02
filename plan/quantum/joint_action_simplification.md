# QExpr update for joint actions and expression manipulation

**Status — complete.** Canonical `simplify` now reduces complete products
before interpreting formal adjoints in joint Fock actions. This preserves
the public API, the flat `QExpr` representation and the
[quantum execution contract](formalisms.md#quantum-execution-contract).
The [original simplification plan](algebra_simplification.md) describes
the prepared algebra rules that the fix should reuse.

## One contraction algorithm for canonical expressions

A contraction reduces a term to a weight and the factors still present.
For four states on one system, the same inner product $c = \langle u,v\rangle$
occurs in each row.

| Expression | Result | Open endpoints |
| --- | --- | --- |
| `u' * v` | `c` | None |
| `x * u' * v` | `c * x` | Output |
| `u' * v * y'` | `c * y'` | Input |
| `x * u' * v * y'` | `c * x * y'` | Input and output |

1. Separate scalar weights from ordered factors. Apply linearity within
   the rewrite budget. Adjointing a term conjugates its coefficient and
   reverses its factors. Keep an operator polynomial factored when no
   contraction requires distribution.
2. Group factors by system, preserving the order on each system. Consult
   the prepared actions and overlaps needed by each group. A commutator
   between two operators has no bearing on a pair of basis states.
   Local reductions may be reused within a call, with their step costs.
3. Multiply the weights and restore the surviving factors. A fully
   contracted term contributes a scalar. An open result keeps its
   endpoints, including when its coefficient vanishes. Collect matching
   terms without swapping noncommuting operators.
4. If a required action, overlap or domain condition remains unknown,
   leave it to the general rewrite rules with its evidence intact.
   An orthogonal overlap cannot erase a pending denominator condition.

Test equivalent arrangements of the same contraction, including weighted
bras, superpositions on both sides and permutations of independent systems.
The [dressed-state benchmark](../../benchmark/dressed_amplitudes.jl) times
the 28 overlaps in the [coupler demo](../../demos/two_qubit_one_coupler_v2.ipynb)
separately from constructing its perturbative states.

## Matrix elements with symbolic coefficients

The [two-qubit notebook](../../demos/two_qubit_one_coupler.ipynb) filters
the expanded, normal-ordered Hamiltonian down to 16 terms. For the coupler
transition, each term gives a product of three local matrix elements.
For example, a qubit–coupler exchange changes both occupations. Its
diagonal matrix element vanishes because the resulting ket is orthogonal
to the initial state. The coefficient still needs a valid domain.

The direct contraction separates scalar weights, groups operators by
system in their written order and applies declared actions to each ket.
Composite eigenrules retain their priority over individual ladder actions.
The remaining bra and ket supply the overlap. Repeated local matrix
elements share a cache within the call, including their step costs.
An unknown action or pending guard leaves the general simplifier responsible
for the original expression.

On Julia 1.13.2 with default optimization, the median of seven warm runs
of the notebook's transition was as follows. Both runs returned
$\sqrt{8 E_{C c}E_{J c}}-E_{C c}$ with zero measured compilation time.

| Expression | Before | After | Bytes before | Bytes after |
| --- | ---: | ---: | ---: | ---: |
| Prebuilt expression passed to `simplify` | 305.225 ms | 3.449 ms | 345,454,304 | 2,461,472 |
| Full expression including the four state calls | 308.790 ms | 4.180 ms | 345,757,504 | 2,764,672 |

The [benchmark](../../benchmark/joint_fock.jl) also constructs a standalone
16-term example. Its coefficients start from the zero-point amplitudes,
so the timing includes more scalar reduction than the notebook's
already simplified coefficients.

## Earlier verification results

All 4,597 assertions passed on Julia 1.13.2 before and after cleanup.
The package ambiguity check was empty. All 18 combinations of the demo
occupations and ket orders agreed with the independent occupation formula.
The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb) ran in a fresh
kernel. The reproduction below describes the original failure.

The [Fock benchmark](../../benchmark/joint_fock.jl) measures a prebuilt
six-term Hamiltonian on the occupation `(2,1,0)`. The baseline is the
first working reducer. Each column reports a warm median of three samples
at default optimization.

| Calculation | First working version | After cleanup | Bytes before | Bytes after |
| --- | ---: | ---: | ---: | ---: |
| State action | 25.081 ms | 22.896 ms | 33,852,016 | 33,353,680 |
| Matrix element | 36.940 ms | 21.514 ms | 31,461,936 | 21,406,832 |

Reading the system tuple directly removed a small allocation per factor.
The larger matrix-element saving came from resolving eligible basis overlaps
after local actions. Scoped facts, custom rules and unknown overlaps keep
the checked path. The four Bell measurements and the Bell reduction cell
retained their previous allocation counts. Reducing allocations for the
state action remains an opportunity for further work.

## Delivery order

The first three changes form one independently releasable fix. Each later
change can be evaluated against that working version. Assign the coding,
test and example work to Sol agents. The coordinator reviews the results
against the checks below. Paths under `src` are relative to
[`quantum/formalisms/canonical/`](../../src/quantum/formalisms/canonical/).

| Change | Ownership and files | Completion check |
| --- | --- | --- |
| 1. Capture the failure | Test owner, `test/quantum/canonical/joint_expressions.jl` | Reproduce both errors below with a self-contained algebra. Record the passing reverse order and term-by-term controls. |
| 2. Reduce complete products | Simplifier owner, `simplification/joint.jl` and the call boundary in `simplification/local.jl` | Both ket orders, explicit and held bras, and pre-distributed expressions agree. Local action code receives one system at a time. |
| 3. Check sums, guards and cost | Same simplifier owner, test owner and example owner, `test/integration/joint_measurement.jl` and `examples/algebra_simplification.ipynb` | Verify all 18 demo cases, superpositions, invalid inputs and budgets. Run the full suite, ambiguity check and benchmarks. Ship the fix here. |
| 4. Separate responsibilities | Simplifier owner, `canonical.jl` and `simplification/` | Move functions only. Verify include order, unchanged method dispatch and all previous answers. |
| 5. Simplify manipulation helpers | Transformation owner, `expressions.jl` and `transformations/` | Remove duplicate reconstruction or matching where the contracts agree. Check each public operation independently. |
| 6. Measure grouping | Simplifier owner, `simplification/joint.jl` | Compare tuple access with current set construction. Keep the change if allocations improve without a correctness or recurring time regression. |

Start the test fixture and the baseline measurements together. One owner
edits the reducer through changes 2–4. Begin the file moves after the
correctness checks pass so a regression can be isolated to a single change.
Keep the user's demo as a read-only verification input.

## Reproduction and diagnosis

Use two instances of the notebook's Boson algebra with `N = a' * a`,
the Fock eigenvalue and ladder actions, `[a, a'] => 1` and `@order a' a`.

~~~julia
b1, b2 = Boson(:b1), Boson(:b2)
h = b1.N + b2.N
p = b1.fock(1) * b2.fock(0)
r = b2.fock(0) * b1.fock(1)
~~~

In a fresh Julia session, `p == r` under the disjoint-system equality
rule. The two matrix elements must agree.

| Expression | Before the fix | Verified result |
| --- | --- | --- |
| `simplify(p' * h * p)` | `DimensionMismatch` | `1` |
| `simplify(r' * h * r)` | `1` | `1` |
| `simplify(p' * b1.N * p + p' * b2.N * p)` | Full-space adjoint error | `1` |
| `simplify(p' * b1.N * p) + simplify(p' * b2.N * p)` | `1` | `1` |

The six-term `H4` in the two-qubit, one-coupler demo failed on all six
orders of the three kets for each of `(0,0,0)`, `(1,0,0)` and `(2,1,0)`.
The state supplies the right systems. The failure arises during rewriting.

1. [Scalar contraction](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
   declines this algebra. Its eligibility check excludes commutators and
   composite action patterns. Keep this restriction until rule precedence
   can be proved for any broader fast path.
2. [Joint simplification](../../src/quantum/formalisms/canonical/simplification/joint.jl)
   runs each algebra's symbolic actions over the entire product before
   grouping by system. In [the local sum step](../../src/quantum/formalisms/canonical/simplification/basis_actions.jl),
   the factors next to one another are `h` and just the first ket.
   The first branch can become a ket on system 1 while the second still
   has an open operator on system 2. Adding those partial results is invalid.
   A zero eigenvalue can hide the error by removing one branch.
3. Even with the product distributed by hand, `joint_domain_conditions`
   visits the unreduced summands. It can reach `interpret_canonical` on
   a local word containing `a'` before its Fock action runs. The algebra
   gives an action on these basis states. It supplies no proof that this
   adjoint is bounded on the entire space. The later joint distribution
   pass cannot help once either earlier step throws.

## Changes 1–3. Fix the canonical simplifier

**First, reproduce both failures in tests.** Add a small self-contained
fixture in [joint expressions](../../test/quantum/canonical/joint_expressions.jl).
Use the same declarations as the demo so the regression reaches the
general path. A primitive diagonal operator alone can take the fast path.

**Then let the joint reducer handle complete products.** Keep the direct
contraction and ket shortcuts ahead of this work. For products requiring
declared formal actions, replace the loop over all algebras on the whole
expression with the following sequence, before composite domain inference.

1. Validate the original endpoints. Preserve the constructor's requirement
   that each side cover the operator. For a held adjoint of a full-domain
   state, expose its factors using the existing safe adjoint rules when
   needed. This covers the lazy bra made by `expectation`.
2. Try `joint_word_groups` first. When every factor belongs to at most one
   system, gather its factors in written order, keep commuting weights once,
   and use `replace_joint_words` and `simplify_joint_word`. Only the local
   word and its bound algebra go to the local basis-action code. A ket on
   an untouched system survives, and a closed spectator supplies its overlap.
3. If a sum spans systems and blocks grouping in a state action or matrix
   element, split **one** sum inside the complete product. For
   `L * (A + B) * R`, form `L * A * R` and `L * B * R`. Retain both contexts,
   including state factors, weights and signs. Extract the branch construction
   from `distribute_joint_product`. Its current replacement check also calls
   `joint_domain_conditions`, so moving that function earlier would still
   encounter the adjoint error. Process already distributed sums by the
   same branch reducer. Handle sums of states on either side this way too,
   conjugating bra weights and retaining every cross term.
4. Reduce each complete branch before checking domains that require an
   interpreted local word. Check pairings, original and resulting exposed
   endpoints, and any pending conditions. Use the declared local action
   checks as evidence only where they apply. Never infer totality from a
   matching endpoint alone. Preserve guarded terms and unsupported valid
   expressions, and keep existing errors for invalid products and explicit
   map generation. Decline an unproved rewrite without dropping a summand.
5. Combine reduced branches once. Scalars get exact coefficient reduction.
   State results keep the original systems, pairings and bindings even when
   every contribution vanishes. Prefer the same zero as `simplify(0 * p)`
   where valid. Continue ordinary checked simplification and apply default
   ordering at the existing outer boundary.

Limit this distribution to actions and contractions. Leave an operator
polynomial such as `(A+B)^4` factored until explicit `expand`. Share the
call's remaining steps, cycle checks, basis values and local word cache.
Check branch growth against the remaining budget before allocating, charge
work on cache hits and avoid restarting public `simplify` for each term.
Keep `expand`'s separate `max_terms` behavior. No basis enumeration, global
ordering of sites, new tensor maps or changes to measurement wrappers.

### What happens at each boundary

| Input | Decision |
| --- | --- |
| Operator acting on an incomplete ket, or a bra missing an operator system | Retain the existing construction error, even if one of the summands could annihilate the state. |
| Direct basis or contraction shortcut succeeds | Return through the current shortcut. Do not allocate a branch list. |
| Complete local words are available | Reduce in original per-system order. A weight outside the product contributes once. An untouched bra and ket on a spectator system contribute their actual overlap. |
| A joint state or operator sum prevents grouping | Take one eligible sum at a time in written order. Recurse on each complete branch using the existing call's cache and step counter. A previously distributed sum starts directly at this step's branch reduction. |
| A branch has an unknown overlap or an unresolved guard | Keep its symbolic contribution and the guard. If recombination cannot preserve the original obligations, decline the enclosing rewrite. |
| A sum occurs only in a product of operators | Keep the current operator rules and explicit expansion policy. |

For example, reducing `p' * h * p` gives two closed branches. The
`b1.N` branch combines the local matrix element 1 with the overlap 1 on
system 2. The `b2.N` branch combines the overlap 1 on system 1 with the
local matrix element 0. Reversing the tensor factors leaves these local
sequences unchanged. Reversing two operators on **one** system can
change the answer and must still require a declared exchange rule.

### Guard and termination rules

- Keep `joint_domain_conditions` strict. It also serves traces, frame
  transformations, scoped rewriting and property checks. Confine the
  earlier reduction to declared actions in the simplifier. Check the
  original scalar and leaf obligations before dropping a zero branch.
  An unsupported adjoint retains the ordinary checked path. In particular,
  a rule for the whole word `a' * a` gives no standalone rule for `a'`.
- Retain the branch's local scope through reduction. Reattach the incoming
  scope when combining results. Cache using the existing exact keys.
  Equality of expressions can ignore coefficient overrides, so it cannot
  identify interchangeable cached results across calls.
- Split only when a sum is consumed or a held state adjoint is safely
  exposed. Visit branches in sequence, with a preflight check on their
  count. Charge each accepted distribution and replay the recorded cost
  of a cached local reduction. Avoid constructing the full Cartesian
  product. A failed attempt must leave the original expression intact.
  Preserve the current step-limit and cycle errors.

## Change 4. Organize the simplifier

The [canonical simplifier rebuild](simplifier_implementation.md#implementation-record)
completed this split and put local and joint actions under one scheduler.

| File under `simplification/` | Responsibility |
| --- | --- |
| `entrypoints.jl` | Public overloads for `simplify`, `interpret` and `action`. |
| `scheduler.jl`, `context.jl` and `validation.jl` | Work scheduling, scoped evidence, budgets and replacement checks. |
| `basis_actions.jl` and `rules.jl` | Declared basis actions and rule matching. |
| `local.jl` and `joint.jl` | Local coefficients, formal operator laws and ordered grouping of joint words. |
| `contraction.jl`, `scalar_contraction.jl` and `contraction_assembly.jl` | Component traversal, action and overlap evaluation, and collection of weighted terms. |

Update [the canonical include list](../../src/quantum/formalisms/canonical/canonical.jl),
the [source inventory](../source_inventory.md) and any links to moved code.
Verify standalone loading of core and shared quantum expressions. Compare
the exact step boundary in the existing repeated-action test, which succeeds
at six steps and fails at five.

## Change 5. Simplify expression manipulation

1. **Product reconstruction.** Reuse [`quantum_rebuild`](../../src/quantum/formalisms/canonical/expressions.jl)
   for replacing one operand of a flat product in local and joint distribution.
   Preserve signs and scope. [Explicit expansion](../../src/quantum/formalisms/canonical/transformations/expansion.jl)
   additionally combines branches, inserts spectator identities when needed
   and enforces `max_terms`. Share only operations with identical semantics.
2. **Term selection.** Keep [`ordered_weight_and_word`](../../src/quantum/formalisms/canonical/transformations/coefficients.jl)
   as the coefficient extraction primitive. Factor the common single-body
   comparison out of [`terms`](../../src/quantum/formalisms/canonical/transformations/selection.jl)
   and [exact selection](../../src/quantum/formalisms/canonical/transformations/set_zero.jl).
   Keep target normalization, scalar-only matches and repeated-word checks
   explicit. Preserve the [ordering](../../src/quantum/formalisms/canonical/transformations/ordering.jl)
   fallback for a coefficient whose domain is unresolved.
3. **Substitution and scope.** Document which callers build incomplete
   internal products and where the complete result is checked. Keep
   [substitution](../../src/quantum/formalisms/canonical/transformations/substitution.jl)
   simultaneous, with longest contiguous matches, replacement bindings
   and role checks after a change of space. Rebuild symbolic powers through
   the existing power constructor when their exponent changes.

Check the manipulation contracts on `H = 2*b1.a + 3*b1.a^2 + b2.N`.
Selecting the square must retain its weight. Exact removal of the linear
term leaves the square and the second system intact. Selecting only the
square can narrow the result to system 1. Removing the only term on system
2 with `set_zero` must preserve the input's support. Check wildcard and
written-order matches separately from joint equality. Verify `substitute`
and finite `sum` expansion both turn an exponent of two into two factors.

## Change 6. Measure grouping

Use `canonical_expression_systems` directly inside `joint_word_groups`
to avoid creating a set for every factor. Keep the first-seen order of
systems, indices within each group, scalar indices and the existing
`nothing` result for an indivisible multi-system factor. Check all consumers,
including [map generation](../../src/quantum/formalisms/canonical/realization.jl),
[properties](../../src/quantum/formalisms/canonical/simplification/joint_properties.jl)
and [partial traces](../../src/quantum/formalisms/canonical/representations/partial_trace.jl).
Keep the reusable buffers in `contraction_words!`. A closed overlap still
mentions a system but cannot supply a missing ket.

The following baseline was measured before implementation with Julia
1.13.2, default optimization and `--startup-file=no --project=.`. The
benchmark scripts report the median of three samples after warm-up.

| Calculation | Time (ms) | Bytes | Allocations |
| --- | ---: | ---: | ---: |
| Four Bell measurements | 0.690 | 463,248 | 7,916 |
| Joint flip | 0.041 | 30,384 | 448 |
| Bell reduction cell | 2.174 | 1,700,440 | 26,492 |
| `ptrace(ρ, a.space)` | 0.081 | 110,112 | 1,622 |

These measurements protect existing behavior. For the failing Fock case,
record the first successful warmed run after change 3 as the comparison
for changes 4–6. Measure the prebuilt `H4` action and matrix element
separately from constructing the Hamiltonian or rendering it in a notebook.
Investigate repeatable regressions independently of first-call compilation.

## Acceptance checks

- Check both ket orders and both summand orders for `h`, including two
  nonzero occupations. Test the action, explicit bra product, held bra,
  `expectation`, and an already distributed sum. Check the result twice
  for stability. Keep an incomplete state as a negative control.
- For three independent modes use arbitrary exact weights on `Nᵢ` and
  `(aᵢ')^2 * aᵢ^2`. Compare each permutation with the independent value
  `Σᵢ (ωᵢ nᵢ + κᵢ nᵢ(nᵢ-1))`. Include vacuum, unequal occupations,
  a spectator and a mixed term on two sites. Check the vacuum ket's
  endpoints as well as its zero matrix element.
- Let `q = b1.fock(0) * b2.fock(1)` and `X = b1.a' * b2.a + b2.a' * b1.a`.
  Require `X*p → q`, `q'*X*p → 1` and `expectation(p+q, X) == 2`.
  Both diagonal elements vanish. Check `expectation(p + im*q, X) == 0`
  to catch incorrect conjugation.
- Exercise restricted domains, unresolved overlaps, denominator conditions,
  overridden bindings, competing rules and a low step budget. Preserve
  the existing exact budget tests, operator-only factoring, symbolic
  powers, selection, substitution and same-system noncommutativity.
- Run the [full suite](../../test/runtests.jl), ambiguity checks, the
  [joint measurement](../../benchmark/joint_measurement.jl) and
  [Bell reduction](../../benchmark/bell_reduction.jl) benchmarks. Compare
  warm timings and allocations with a baseline from the same environment.
  Rerun the demo calculation in a fresh process and add a short permutation
  example to the [simplification notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb).
