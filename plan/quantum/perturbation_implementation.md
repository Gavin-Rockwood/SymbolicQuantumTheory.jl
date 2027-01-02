# E5 implementation plan

**Goal.** Start with an eigenket, possibly carrying free indices, and
compute the dressed subspace, energies and individual states justified by
the available action rules. Use the same calculation for an isolated level,
a resonant multiplet and a chosen device block. The [design](perturbation.md)
gives the derivations. This plan resolves the [review findings](perturbation_review.md)
and defines the interfaces between the implementation tasks.

## Delivery record

The local implementation passed all 6,089 package tests. The VitePress
site built with executable examples in the [state guide](../../docs/guide/states.md),
[effective Hamiltonian guide](../../docs/guide/effective.md) and
[Kerr calculation](../../docs/examples/kerr.md). The
[runtime probe](../../benchmark/expression_runtime.jl) checks the indexed
spectral sum, coupled oscillator shift and dressed occupation for formal
map calls.

The [two-mode notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/perturbation.ipynb) checks the
symbolic detuning and normalization. The [three-mode device notebook](../../demos/two_qubit_one_coupler_v2.ipynb)
uses the circuit procedure's oscillators, tests the harmonic-gap SW
limit, and finds a 6.41439 MHz splitting at the example crossing.
An independent four-level-per-mode matrix calculation checked all four
logical states through second order. The maximum eigenvalue-equation
residual norm was below $6.4\times10^{-17}$ and the largest normalization
coefficient error was below $9\times10^{-19}$. The finite matrix was a
check on the example. The solver itself follows the action rules.

The implementation targets static Hermitian polynomial perturbations.
Unresolved symbolic splittings remain projected problems. Some larger
numeric blocks use floating-point diagonalization. Inspect `conditions`,
`unresolved` and each branch's `state_order` before using its ket.
Substitute into states or coefficients directly. Rerun the solve when
parameter changes can change the retained sector.

## Decisions for the public interface

| Request | Result |
| --- | --- |
| `eigenket(:ψ, H)` | A nonzero named eigenstate with a scoped symbolic eigenvalue. No completeness or norm assertion. |
| `eigenket(:ψ, H; index=n)` | A member of a discrete orthonormal, complete family. Both `orthonormal` and `completeness` default to true for indexed calls. Tuple labels work componentwise. |
| `eigenket(:ψ, H, E; index=n)` | Same family semantics with the specified energy. An energy independent of the label may be degenerate. |
| `eigenvalue(H, u)` | The scalar implied by the action, including zero. Diagnose a missing law. Never create a new law by inspecting a general ket. |
| `@eigen H` or `EigenFamily(:ψ, H, labels)` | An inferred indexed scalar. Preserve the enclosing declaration's norm and span guarantees. Keep all explicit forms working. |
| `sum(u*u', n)` | A held sum over the unambiguous family domain. Use the explicit domain form for restricted sums. |
| `perturbation(H0, V, seed; order=2, parameter=λ, relations=facts)` | One solve. A tuple of seeds selects an ordered retained block. A tuple of perturbations represents successive positive powers of λ. |
| `transform(A, result)` | The polynomial matrix of the observable in the retained dressed basis, in the same order as the effective Hamiltonian. |

Use a symbolic real parameter by default. The input polynomial is specified
by the caller. Count total degree, including a degree-two direct interaction.
`order=r` caps calculations at degree r. Never silently increase it to
obtain an individual eigenvector. Preserve coefficients when evaluating
at a numerical parameter, including zero or one.

## Work packages and ownership

Sol owns every code change. The three tracks can begin independently using
the interface below. The release sequence follows the gates at the end.
Keep the current worktree, including previous notebook and display changes.
Keep the generic algorithms independent of canonical quantum mechanics.

### A. State declarations and spectral sums · Sol Notebook

Own the eigenstate API, canonical state and algebra rules, spectral sums,
display and their tests. Own the package export list and canonical include
list. Extend existing test files or include new focused files from them.

1. Establish a scoped, immutable family identity. Include the original
   operator and space, family name, label structure and scope. Exclude
   actual label values and dummy names. Compatible independently created
   members must work with one another and the original bound operator.
   Do not weaken rejection of unrelated algebra instances. Detect
   contradictory flags or energy laws when combining declarations.
2. Represent the inferred eigenvalue as a Symbolics-compatible expression
   with the same free labels as the ket. Reuse action lookup. Keep real
   values for Hermitian operators and support existing explicit complex
   laws where appropriate. Avoid global registries and generated code.
   Substitution, index renaming, adjoints, display and free-index discovery
   must agree on the labels. An ordinary physical parameter is not an index.
3. Use an abstract family domain when no range is given. A known finite
   orthonormal complete family must match the space dimension. Preserve
   existing `@basis`, `@eigenfamily`, general `ket` and explicit unindexed
   constructor behavior. Check all four combinations of the flags.
4. Extend the existing two-argument sum inference alongside many-body
   modes. Scope binders without capture. Recognize a resolution or spectral
   decomposition only with complete, orthonormal, exactly-once coverage.
   A subset remains a projection or a weighted restriction. Contract on
   a ket with proven membership, keep unknown membership formal and leave
   unrelated sums alone. Never enumerate an unknown or infinite set.
5. Test direct construction against substitution, independent instances,
   two observables, tuples, repeated energies, shifted and partial ranges,
   held spectral actions and existing mode sums. Coordinate the canonical
   state representation with track C as soon as it is chosen.

### B. Block recurrence and branches · Sol Procedure

Own `src/quantum/algorithms/` and numerical or algebraic reference tests
for the recurrence and branches. Add the generic tests as a separate file
included by `test/runtests.jl`. Coordinate the callback interface with C
before implementing. Use the existing dependencies.

1. Replace the isolated-state recurrence with one block recurrence.
   The input is an ordered collection of keys, degree, number of interaction
   coefficients, diagonal energy callback, sparse action callback, gap
   classifier, scalar reduction and checked division. Return ordered keys,
   sparse columns of D and small matrices K at each degree, plus conditions
   and discovery status. Use a shared solve-local cache. Preserve exact
   values through the arithmetic and the public conversion.
2. Initialize $D_0=B$, $K_0=E$. Use the
   [recurrence](perturbation.md#one-mathematical-contract), including
   $[E,C_n]$ for unequal energies. Collect paths before testing divisors.
   On a surviving zero external gap, add the partner in deterministic
   discovery order and recompute affected coefficients. Keep the action
   cache. Stop with a useful diagnostic at a work limit. An undecided
   gap never authorizes division. Retain the last established subspace.
3. Within each common energy, remove shared scalar coefficients and factor
   out the first splitting power. Resolve simple branches and recurse into
   repeated subspaces. Apply the block reduction again for couplings to
   already separated branches. Preserve exact solutions for diagonal and
   tractable two-level cases including complex phases. Use numeric Hermitian
   diagonalization for numeric blocks when appropriate. Return genuinely
   unresolved symbolic eigenproblems rather than introducing floating values.
4. Compose the internal eigenvectors with D by truncated convolution.
   The leading vector fixes the phase. An isolated level can have state
   order r. A splitting at degree s generally justifies state order r−s,
   unless higher information follows from proved structure. Report the
   next degree needed. A repeated eigenspace at the order limit has no
   arbitrarily chosen eigenvectors. Preserve its common energy series.
5. Test the three-state chain, unequal diagonal energies, a partially
   split triplet, persistent degeneracy, a complex exchange and
   $K=\lambda^2 Z+\lambda^3 X$. Check Hermiticity, $HD=DK$, $D^\dagger D=I$
   and eigenvector residuals degree by degree. Compare projectors across
   permutations and phase choices.

### C. Canonical action and results · Sol Parameters

Own canonical perturbation files under `transformations/`, canonical
perturbation tests, the runtime benchmark and the public result adapter.
Coordinate with B on where the result types live. Keep other transformations
and the SW API backward compatible.

1. Accept a single ket or ordered tuple of independent orthonormal kets.
   Resolve symbolic labels and composite $H_0$ from algebra actions.
   Support scoped `eigenvalues`, `actions` and `orthonormal` declarations
   as in the [doublet example](perturbation.md#what-the-user-supplies-for-a-degenerate-pair).
   Validate endpoints, Hermitian matrix elements where known, a diagonal
   unperturbed action, unit norm and overlaps. Reject duplicate columns,
   contradictory rules and ambiguous orthogonality before matrix arithmetic.
2. Use sparse actions and local caches, including independent products.
   Handle powers and adjoints of declared ladders directly. Never require
   boundedness to apply a declared adjoint rule. Drop a zero branch before
   creating a forbidden label. Do not request formal maps. Exercise
   symbolic $n$, the vacuum and exact roots, complex phases and rational
   conversion at the immutable expression boundary.
3. Distinguish a certified family or closed sector from a finite search.
   A supplied tuple selects a block. It does not certify every degenerate
   partner. Surface unresolved gaps, incomplete searches and missing actions
   explicitly. When a complete symbolic family supplies only matrix elements,
   keep the formal spectral action and missing conditions. Never infer
   a nonzero gap from different labels. Retain explicit near-resonant blocks.
4. Build `PerturbationResult` with ordered bare states, dressed columns,
   `effective_hamiltonian`, degree-indexed coefficients, `branches`,
   `unresolved`, `parameter`, requested `order` and `block_order`.
   Each branch supplies `state`, `energy`, both coefficient tuples,
   `state_order`, `energy_order` and overlaps with the seeds. Entry k+1
   always represents degree k. Direct single-branch properties are allowed
   only for one unambiguous branch. Always distinguish unknown corrections
   from exact zeros. Store the information required for replay.
5. Implement `transform(A, r)` by contracting $D_i^\dagger A D_j$ only
   for $i+j\le r$. Verify the retained basis convention against finite SW
   and against direct contraction with an observable that mixes branches.
   Include spectral and perturbative operations in the zero-map probe.

## Contract between the algorithm and canonical expressions

Track C passes ordered state keys and local callbacks to track B. The
agreed internal entry points are

~~~julia
block = perturbation_block(seeds, order, degrees, energy, action,
                           classify, divide, reduce, limit)
parts = perturbation_branches(block, classify, divide, reduce, limit)
~~~

`energy(key)` returns the bare energy. `action(j, key)` returns a
sparse column keyed by the resulting states, without a power of λ.
`classify` distinguishes a zero gap, an established nonzero gap and
an unknown gap. `divide` checks the denominator. `reduce` canonicalizes
scalar values before testing for cancellation. Only the adapter knows
about `QExpr`, `Relations` and Hilbert space endpoints.

The block carries `keys`, `columns`, `matrices`, `conditions` and
`block_order`. The first axis of the coefficient collections counts
degree starting at zero. Each column is sparse in the original space.
The internal matrices use the current key order. The public adapter
exposes `bare_states`, `dressed_columns`, `column_coefficients` and
`hamiltonian_coefficients`, with the same ordering. Branch vectors
are separate from the block columns. Keep `discovery`, `conditions`
and `unresolved` accessible independently of any branch, and give
each branch a `next_order` when a later calculation is needed.

| `discovery` | What was established |
| --- | --- |
| `:complete` | The calculation covers a proved complete finite basis. |
| `:closed` | All channels in the explored sector stay inside it. |
| `:searched` | The actions needed through the computed degree were resolved. Other sectors may exist. |
| `:incomplete` | A missing action, undecided gap or work limit prevented a requested step. |

An explicit `closed=true` requests validation of the supplied sector
against every perturbation channel. A transition outside that sector
contradicts the assertion. The default permits virtual transitions out
of the retained space.

## Integration sequence

1. **State gate.** Run existing eigenfamily, operator-function, indexed-sum
   and many-body tests alongside track A. Check a free label on a bound
   algebra and a standalone operator. Protect all existing constructor forms.
2. **Block gate.** Integrate B and C. The chain $H_0=\mathrm{diag}(0,\Delta,0)$
   with unit adjacent links must discover both endpoints from a single seed.
   The shifts are $0,-2/\Delta$. Verify the same block from two seeds.
   Test a symbolic oscillator, high occupation without a cutoff and a
   local two-state declaration. Compare specialized symbolic results with
   direct vacuum and low-occupation solves.
3. **Branch gate.** Test a first-order doublet, a second-order splitting,
   unresolved branches and bounds. Keep earlier energy and normalization
   tests. Update the draft tests which previously expected a resonance
   error to assert the new block behavior instead.
4. **Device gate.** After the interfaces stabilize, Sol Notebook owns
   the short example and `demos/two_qubit_one_coupler_v2.ipynb`. Reuse
   the procedure history and full Kerr spectrum, with coupler links in
   degree one and direct exchange in degree two. Check independent tensor
   matrices and the [analytic expressions](perturbation.md#coupled-duffing-acceptance-calculation).
   Off resonance subtract the dressed vacuum. At resonance subtract the
   vacuum from both block eigenvalues. Check the avoided crossing, leakage,
   coupler occupation and the harmonic-gap SW limit. Keep the final
   effective two-qubit Hamiltonian and previous checks.
5. **Documentation and release gate.** Sol Procedure updates the teaching
   articles after the API settles. Execute the Julia suite, examples,
   documentation build and `benchmark/expression_runtime.jl --require-zero`.
   Record what passed and any unresolved limits. Do not mark E5 complete
   on the strength of the plan or prototype alone.

Keep the work local. Later tasks include time dependence, non-Hermitian
perturbations and multivariate series. The existing [F2 work](roadmap.md#f-many-body-systems)
remains queued separately.
