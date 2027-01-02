# Review and rebuild plan for canonical simplification

The findings below describe the implementation at the time of review.
The [implementation record](simplifier_implementation.md#implementation-record)
tracks the replacement of those passes with a shared scheduler and
factored contraction. The public `QExpr`, `@algebra`, `Relations` and
Symbolics interfaces remain in place.

Start with [the four shapes of an overlap](joint_action_simplification.md#one-contraction-algorithm-for-canonical-expressions)
to see how one reduction can produce a scalar, a ket, a bra or an
operator. For the current behavior see [results and limits](#results-and-limits).

## Findings

### 1. A held function can block unrelated simplification

In [the entry point](../../src/quantum/formalisms/canonical/simplification/entrypoints.jl),
`simplify_quantum` returns early when any operator function remains after
[function reduction](../../src/quantum/formalisms/canonical/operator_functions/actions.jl).
The remaining pass works on coefficients. It skips ordinary product
rules in the rest of the expression.

```julia
@algebra Probe begin
    @operator A
    @operator X :hermitian :unitary
end
simplify(Probe.X * Probe.X)
simplify(cos(Probe.A) + Probe.X * Probe.X)
```

The first call gives the identity. In the second, the square survives.
The same issue occurs with `exp`, `sin` and symbolic powers. Reversing the
summands makes no difference. A positive integer square was a working
control. Treat an opaque function as an indivisible factor for rules that
do not know about it. Continue reducing the other summands and adjacent
products. Do not distribute a function over a sum or expand a series.

### 2. Ordering can expose rules that never run

```julia
@algebra OrderedProbe begin
    @operator A B C D E
    @commutators begin
        [B, A] => C
    end
    @products begin
        C * D => E
    end
    @order A B
end
e = OrderedProbe.B * OrderedProbe.A * OrderedProbe.D
simplify(e)
simplify(simplify(e))
```

The old first result was `A * B * D + C * D`. The second was
`A * B * D + E`. [Default ordering](../../src/quantum/formalisms/canonical/transformations/ordering.jl)
ran last, leaving corrections that could themselves match product
rules. The scheduler revisits changed products and their parents,
so the first call now produces `A * B * D + E`.

### 3. Equivalent contractions used to take different routes

The [coupler benchmark](../../benchmark/dressed_amplitudes.jl) evaluates
28 products of a basis bra and a perturbative state. The original scalar
evaluator excluded algebras with composite actions or commutators. A
separate declared-action evaluator expected an operator adjoint in the
expression. A bare overlap in an oscillator algebra could miss both.
The joint fallback repeatedly distributed the product, rebuilt trees and
checked domains. It spent over twelve seconds on the warm cell even though
building all the products took under two milliseconds.

The revised [contraction code](../../src/quantum/formalisms/canonical/simplification/scalar_contraction.jl)
groups ordered factors by system and reduces local products. It shares
the local contraction with trace calculations. The earlier idea of
recognizing a leading string of bras was rejected. A scalar in front of
that string or a sum on the left could disable the optimization.

The unchanged projection calculation produced identical entries before
rounding on Julia 1.13.2 with default optimization. This comparison uses
one warm sample of the original and the median of seven warm samples of
the shared contraction. Both measured zero compilation time inside the
benchmark function. The setup, notebook runtime and renderer are excluded.

| Warm calculation | Original | Shared contraction |
| --- | ---: | ---: |
| Build, simplify and format the numerical matrix as QExpr values | 12,348.8 ms | 12.16 ms |
| Allocated bytes | 18,533,209,704 | 9,282,568 |
| Simplify the 28 prebuilt expressions separately | 12,427.5 ms | 10.39 ms |

The rows are timed independently. Replaying the first 15 code cells from
the notebook and then running the projection cell three more times at
global scope gave a median of 67.08 ms, including 51.66 ms of compilation.
All 28 values matched the original on every repeat. These measurements
cover Julia execution only. The notebook front end was not timed.

The shared algorithm has a measurable setup cost. In a separate check at
`-O0`, the following medians use three warm samples on each revision.
These small samples are useful for tracking allocation changes. Short
timings can vary with system load.

| Calculation | Original ms | Shared ms | Original bytes | Shared bytes |
| --- | ---: | ---: | ---: | ---: |
| Three-mode Fock action | 17.019 | 1.172 | 22,292,048 | 1,146,504 |
| Fock matrix element | 0.700 | 0.475 | 716,176 | 402,600 |
| H5 coupler transition | 4.746 | 4.234 | 2,541,392 | 1,856,784 |
| Four Bell measurements | 0.854 | 0.914 | 456,464 | 492,072 |
| Joint flip | 0.047 | 0.077 | 29,728 | 47,440 |
| Bell reduction cell | 2.288 | 2.547 | 1,301,992 | 1,375,552 |

Small inputs should benefit from the same algorithm with cheaper setup.
Measure lazy creation of caches and reuse of per-system buffers before
introducing any additional expression classifications.

### 4. The remaining work can still grow combinatorially

`contraction_terms` builds combinations before reducing them. A product
of independent two-term superpositions on k systems has up to 2^k terms.
The work limit bounds this attempt. Falling back to
[joint distribution](../../src/quantum/formalisms/canonical/simplification/joint.jl)
can repeat much of that work. The [explicit expansion operation](../../src/quantum/formalisms/canonical/transformations/expansion.jl)
has a different purpose and should continue to honor `max_terms`.

Both [local collection](../../src/quantum/formalisms/canonical/simplification/local.jl)
and `joint_collect_sum` compare pairs, rebuild a sum after one match and
then rescan it. In a sum of distinct terms the scan is quadratic. Reuse
the stable grouping approach from [coefficient collection](../../src/quantum/formalisms/canonical/transformations/coefficients.jl),
with separate notions of ordered matching and equality on disjoint factors.

### 5. Validation and rule precedence have several owners

The following differences matter when combining the paths.

| Code | What it establishes | Responsibility in the replacement |
| --- | --- | --- |
| [Prepared rules](../../src/quantum/formalisms/canonical/simplification/rules.jl) | Exact form, premises, prevalidated declarations, whole and span matches | Supply candidates in declaration order |
| [Local rewrite checks](../../src/quantum/formalisms/canonical/transformations/rewriting.jl) | Endpoints, linearity, pending conditions, restricted paths and guarantees | Define the acceptance policy |
| [Joint rewrites](../../src/quantum/formalisms/canonical/simplification/joint.jl) | Boundary and condition equality, local result caching, cycle checks | Group disjoint systems and reuse local work |
| [Formal adjoints](../../src/quantum/formalisms/canonical/simplification/basis_actions.jl) | Declared actions available on particular states | Apply the declaration within its certified domain |
| [Trace and partial trace](../../src/quantum/formalisms/canonical/representations/partial_trace.jl) | Which endpoints to close, convergence, dimensions and retained support | Keep these mathematical decisions at the trace boundary |

These checks have different strengths. An endpoint match alone does not
establish that two terms require the same assumptions. A declared action
of an unbounded adjoint on one ket does not license that adjoint on the
whole space. Record the evidence at the rule that proves it, then share
one acceptance policy for replacements. Keep the distinct mathematical
requirements of traces, spectral resolutions and operator functions.

An initial integration probe showed the cost of global eligibility tests.
With two orthonormal product kets `p` and `q`, the overlap
`p' * (p + r*q)` with held exact `r = √2` returned one. Adding a positivity
assumption on an unrelated scalar increased the warm median from 99 μs
to 3,116 μs and allocations from 46,576 to 3,911,696 bytes. These are
seven interleaved samples on Julia 1.13.2 at `-O0`, before tuning. Choosing
the applicable actions per system reduced the same pair to 53 and 57 μs
in the oscillator probe. Other algebras can still fall back when facts
are present. Include this comparison in regression testing. Never drop
the supplied facts to get a faster answer.

## Proposed design

Keep the public immutable expression tree. Build only transient data for
one call. The canonical formalism defines independent systems, adjoints,
basis actions and canonical ordering. Do not move these assumptions to
the shared quantum layer or `core/`. In particular, two site labels in a
single fermion algebra are not independent Hilbert systems.

### One call, one context

The context owns the active algebra bindings, scoped facts, step and
expansion limits, and caches for endpoint summaries, pending conditions,
rule matches and exact local results. Keep caches local to this scope.
Use the original expression and its declaration evidence for cache keys.
Two expressions equal under permutations of independent systems can
still differ in written order, restricted domains or attached guarantees.
Avoid a global cache and avoid allocating a dictionary for every pair
of factors. Allocate the larger tables only when work repeats.

Keep separate accounting for successful mathematical rewrites and work
spent searching. Charge a cached rewrite the same logical steps as a fresh
one. Failed candidates must leave the logical budget intact. Bound
distribution before allocating products. The existing `max_steps` tests
and explicit `expand(...; max_terms)` contract are compatibility checks.

### Keep sums factored until an operation needs their branches

Use each node's existing system support and its input and output
boundaries. Support includes closed subsystems. For example, `u' * v`
can have empty endpoints and still depend on a basis declaration. Preserve
the order of factors on each system and their original positions for
reconstruction. A sum coupling two different systems stays a unit until a
rule requires linearity. A true tensor product of independent sums can
be evaluated locally.

For example, with `a` and `b` independent, reduce
`(a0 * b0)' * (a0 + a1) * (b0 + b1)` as two local contractions,
then multiply the results. For `(a0 * b0)' * (a0 * b0 + a1 * b1)`,
retain the two correlated alternatives. Combining the two local sums
independently here would introduce spurious cross terms. If a coupling
forces distribution, process contributions incrementally and merge equal
residual products. The number of genuinely distinct outputs may itself
be exponential.

### Apply rules to the smallest affected region

1. Try the exact whole-expression laws that need the original structure,
   such as a declared commutator or a complete resolution. Check premises
   and keep declaration order. Only then expose the needed subexpressions.
2. Visit products in their physical order, using the applicable declared
   action on a ket or the justified dual action on a bra. Preserve
   composite eigenrules such as `N = a' * a` ahead of reductions that
   would destroy the match. An unresolved function can remain as an
   operator between otherwise reducible regions.
3. Return the weight, remaining factors and any unresolved conditions.
   Unknown is distinct from zero. A zero result needs the original open
   endpoints and must retain pending domain conditions. Reuse the same
   logic for ordinary overlaps, actions, expectations and surviving
   factors of a trace.
4. Apply admissible identities and products, normalize coefficients, and
   order only declared inversions. Each accepted replacement schedules
   the changed factors, their neighbors and parents for reconsideration.
   Include terms generated by ordering. Detect cycles across rule classes
   using the same context. Do not retry the whole tree until time runs out.
5. Assemble the result once. Keep the first written order for equivalent
   products on independent systems. An empty product returns a scalar.
   A surviving product or sum keeps the necessary algebra bindings.
   Leave held spectral sums, Taylor expansions, numerical evaluation
   and map generation under their existing explicit APIs.

The target is that repeating `simplify` under unchanged facts and
declarations gives the same result after a successful unrestricted run.
This does not require a unique normal form for arbitrary conflicting
user rules. A cycle must produce a useful diagnostic.

### Source boundaries

Keep one public entry point and separate responsibilities within the
canonical formalism. The filenames in this table describe the proposed
destination after cutover.

| File under `simplification/` | Responsibility |
| --- | --- |
| `entrypoints.jl` | Public overloads, explicit scope, budgets and result conversion |
| `context.jl` | Per-call caches, endpoint and domain summaries, step charges |
| `scheduler.jl` | Select the next affected node or span, apply priority and detect cycles |
| `rules.jl` | Prepared matching, scoped premises, exact whole and ordered span matches |
| `validation.jl` | Shared candidate validation with explicit evidence for each omitted check |
| `contraction.jl` | Traverse factored expressions and group connected systems |
| `basis_actions.jl` | Local actions, adjoint actions and pairings in declaration order |
| `contraction_assembly.jl` | Collect remaining products, preserve support and assemble typed results |

Keep ordering laws, operator functions and trace existence in their
current feature folders. Each supplies a local transformation when the
scheduler asks. Retire the separate fixed-point loops in `local.jl` and
`joint.jl` after migrating the useful rules in each.

## Delivery order

Each stage must leave the public API working. Use a private test harness
for comparison during migration. Avoid maintaining two public simplifiers
or exposing a switch that callers have to tune.

| Stage | Work | Exit check |
| --- | --- | --- |
| 0. Characterize | Freeze the two reproducers above, the overlap benchmark, guarded zeros, basis action precedence and step limits. Save representative factored and expanded expressions. | Distinguish current behavior to preserve from known defects to fix. |
| 1. Shared context | Centralize scope, step accounting, local endpoint and condition summaries, and candidate acceptance. Keep the existing rules as producers. | No differences in the preservation cases, including restricted operators, conflicting bindings, reusing a space and low budgets. |
| 2. Scheduling | Introduce a work queue for affected nodes and ordered spans. Run whole matches before child edits. Let opaque functions stop descent only where required. Schedule ordering corrections like other replacements. | Both reproducers simplify in one call. Rule cycles spanning ordering and products are reported. Factored operator sums remain factored. |
| 3. Factored contraction | Feed the shared local contraction from a traversal that reduces independent systems before branching on correlated sums. Remove the old distribution and repeated pairwise collection for migrated cases. | Scalar, bra, ket and operator outputs agree across permutations, conjugation and parenthesization. Increasing the number of independent systems does not create a Cartesian product of branches. |
| 4. Scoped rules | Check each premise in context. Recheck only affected spans after a local action. Retain unknown factors and their guards. Integrate declared adjoint actions and finite resolutions with the same scheduling. | Equality, positivity, indexed labels, nonorthogonal overlaps, zero branches and formal adjoints all preserve required evidence. |
| 5. Cutover | Route local and joint calls through the shared scheduler. Remove superseded pass loops, duplicated matchers and temporary comparisons. Keep explicit expansion, trace existence and matrix construction separate. | Full suite, notebook replay, performance checks and zero formal-map counters pass. |

### Verification

- Compare every supported expression to an independent finite matrix
  calculation on small qubits. Include complex nonorthogonal states and
  entangled sums. For infinite oscillators use known occupation formulas
  and exact finite actions, avoiding identities at a truncation boundary.
- Test every interior overlap in all four output positions. Compare
  `simplify(e')` with the adjoint of the reduced result where defined,
  and check that a second call leaves results unchanged. Check the
  domain, codomain, algebra bindings and pending conditions explicitly.
- Exercise permuted independent systems, conflicting local rules,
  held adjoints, restricted domains and guarded weights multiplied by zero.
  Include a case with a system present only in a canceled operator term.
- Plot or tabulate time, allocated bytes, number of branches and visits
  as the number of systems and number of terms grow. Use operation counts
  for deterministic tests. Keep wall-clock thresholds out of the suite.
  Compare warm medians under the same Julia version and optimization level.
- Recheck [Bell measurements](../../benchmark/joint_measurement.jl),
  [partial traces](../../benchmark/bell_reduction.jl),
  [Fock actions and transitions](../../benchmark/joint_fock.jl), and
  the [dressed amplitudes](../../benchmark/dressed_amplitudes.jl).
  Compare all entries before display rounding. Include compilation,
  formatting and state preparation as separate measurements.
- Run [the full suite](../../test/runtests.jl) and
  `julia --project=. -O0 benchmark/expression_runtime.jl --require-zero`.
  The positive control must register formal operations. The ordinary
  calculations must register none.

## Results and limits

Both original examples simplify in one call. A held function can stay
in the answer while an adjacent product reduces. An ordering correction
can trigger another declared action in the same call.

For independent systems, projecting a product of sixteen binary sums
requires 32 local alternatives. A superposition such as
`a0 * b0 + a1 * b1` must keep each pair together. Its projection onto
`a0 * b1` vanishes. See the [short example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebra_simplification.ipynb).
The linear count applies to independent projections. A connected sum
can still generate many distinct terms.

An unknown overlap can survive a contraction. A missing denominator
condition can keep a zero contribution in the expression. An unresolved
trace can stay symbolic, and `max_terms` limits explicit expansion.
These cases preserve information that a caller can supply later.
The public `max_steps` still limits accepted reductions. A cycle in
declared rules can raise an error before that budget runs out.

The [final verification](simplifier_implementation.md#stage-5-verification)
reproduced all 28 unrounded device amplitudes exactly. The original
calculation took 12,348.8 ms and allocated 18,533,209,704 bytes.
The shared contraction had already brought this down to 12.352 ms and
9,282,568 bytes at the start of the rebuild. With the full scheduler,
the same warm calculation took 16.138 ms and allocated 9,068,408 bytes.
This is close to stage 4 in time (16.033 ms) and reduces its allocations
by 9.5%. The clearest gain over the start of the rebuild is in products
of independent sums. Six binary projections now allocate 158,720 bytes,
down from 975,808. Open Fock actions and repeated local products still
allocate more than at the start of the rebuild.
