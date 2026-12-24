# Review of symbolic eigensystems and degenerate perturbation theory

**Pre-implementation review.** The [E5 implementation plan](perturbation_implementation.md)
records the decisions and tests that followed this review.

**Recommendation.** Keep the [E5 design](perturbation.md), including
`orthonormal=true, completeness=true` for indexed `eigenket` calls.
Resolve the first three decisions below before implementing the public
interface. This review leaves the proposal and paused prototype unchanged.

## Decisions that affect correctness

### 1. Give every indexed declaration one family and one label set

The [constructor examples](perturbation.md#give-a-standalone-eigenket-a-free-index)
require `ψ(n)`, `ψ(m)` and `ψ(2)` to share the same law. The existing
[standalone constructor](../../src/quantum/formalisms/canonical/states/state_families.jl)
attaches an equation to an individual ket. Two independent extensions
of a bound algebra can fail the [binding check](../../src/quantum/algebras/algebras.jl)
even when the displayed labels match. The current
[tests](../../test/quantum/canonical/eigenfamilies.jl) deliberately reject
mixing an original operator with the extended algebra's ket.

Use an immutable family identity scoped to the original Hamiltonian,
space, declaration and label structure. Store an indexed law once.
Keep the original bound `H` usable with its new kets and retain the
existing rejection of unrelated algebras. Detect incompatible laws when
combining expressions. No global registry should be needed.

Give an omitted domain an abstract set belonging to that family.
`sum(ψ(n)*ψ(n)', n)` can then mean all members, even if their range
is unknown. An explicit range needs proof of coverage before it can
give the identity. A shifted index, a repeated label, or summing only
over $m$ at fixed $j$ needs separate treatment. Reject an orthonormal,
complete three-label family on a two-dimensional space when those sizes
are known. A proper subset of a complete family is an important test.

**Acceptance check.** On a bound operator, form `H * ψ(n)`, contract
`ψ(m)' * ψ(n)`, substitute a concrete label and rename the summation
index. All four operations must agree with direct construction.
Two copies of the same algebra must still give independent families.

### 2. Define what the solver knows about a degenerate sector

A complete family gives a resolution of identity. It does not identify
all labels with a particular unknown energy. The
[sector rules](perturbation.md#picking-the-degenerate-sector) recognize
this distinction. Make it observable in the result. Distinguish a
complete eigenspace, a closed invariant sector and a finite search with
unresolved partners. Specify how a caller asserts a sector is closed.
A tuple of seeds alone can simply select the desired retained block.

**Counterexample.** Take $H_0=\operatorname{diag}(0,\Delta,0)$ with
$\Delta>0$ and let $V$ connect adjacent states with unit amplitudes.
Starting from the first ket, the third ket is first reached in two
steps. The degenerate pair has

$$
K_2=-\frac1\Delta\begin{pmatrix}1&1\\1&1\end{pmatrix}.
$$

The shifts are $0$ and $-2/\Delta$. A one-column solve gives
$-1/\Delta$, which is neither eigenvalue. Use this test for automatic
discovery, an explicitly supplied pair, and a work limit that interrupts
discovery. The last case must expose the incomplete result.

Keep exact equality, proved inequalities and undecided conditions
separate for labels as well as energies. For example `ψ(n)` and `ψ(m)`
cannot be two columns of an orthonormal block while $n=m$ remains
possible. Normalize or reject a nonorthogonal input before using
$B^\dagger B=I$. A declaration with `orthonormal=false` remains useful
even when the solver lacks the overlaps required to proceed.

### 3. Give the requested order a precise meaning

The [branch rules](perturbation.md#resolving-the-energy-branches) correctly
allow an eigenket to need more information than its energy. Choose a
visible stopping rule. I recommend that `order=r` cap the total degree
computed by default. Return the established order of each branch's
energy and state, the block order, and the next required degree. Let the
caller explicitly request more work. A known polynomial input with no
higher coefficients differs from an approximation known only through $r$.

**Counterexample.** Compare $K=\lambda^2 Z$ with
$K=\lambda^2 Z+\lambda^3 X$ for Pauli $X,Z$. Their second-order
matrices agree. The positive branch of the second problem begins at
$|0\rangle+\lambda|1\rangle/2$, while the first remains $|0\rangle$.
The second-order matrix alone does not fix the first ket correction.
This is the delayed splitting treated in
[MIT 8.06, section 1.2.3](https://ocw.mit.edu/courses/8-06-quantum-physics-iii-spring-2018/a0889c5ca8a479c3e56c544d646fb770_MIT8_06S18ch1.pdf#page=21).

## Integration and acceptance tests

### 4. Test held expressions before depending on them

The existing [two-argument sum](../../src/quantum/formalisms/canonical/many_body/sums.jl)
infers mode sites. The [held sum](../../src/quantum/formalisms/canonical/transformations/sums.jl)
is a separate object with its own substitution and simplification.
Extend inference through one shared entry point. Define how a held
operator acts on a ket and how a held scalar or ket correction is
represented in a branch. Otherwise the proposed return types cannot
express the formal answers in the plan.

Test $H_{\rm spec}|\psi_m\rangle$ directly, including a restricted
sum, unknown membership and an unrelated free index. Test
`free_indices(eigenvalue(H, ψ(n)))` without the ket in the expression.
Distinguish label variables from physical parameters such as $\omega$.
Check the vacuum by substituting $n=0$ into a symbolic ladder calculation
before any invalid state is constructed.

### 5. Separate the effective basis from the eigenbasis

The [block recurrence](perturbation.md#one-mathematical-contract) has
the correct sign and normalization. Projecting $HD=DK$ onto $B$ gives
$K_n=B^\dagger R_n+[E,C_n]$. The commutator is essential for unequal
retained energies. With SQT's frame, $D=U^\dagger B$ up to a rotation
within the retained subspace, consistent with the
[direct rotation convention](https://arxiv.org/abs/1105.0675).

Return the ordered bare labels and the columns of $D$ alongside $K$.
Specify that `transform(A, r)` returns $D^\dagger A D$ in this basis.
If $C$ diagonalizes the block, branch states are $DC$ and branch
observables are $C^\dagger D^\dagger A DC$, with products truncated by
degree. Test both using an observable that fails to commute with $K$.

### 6. Qualify the Duffing frequency check

The [Duffing example](perturbation.md#coupled-duffing-acceptance-calculation)
has the correct three virtual paths and the exchange signs agree with
[Yan et al., Eq. 33](https://arxiv.org/pdf/1803.09813#page=9) in the
stated approximation. Mark the $|100\rangle$ expression as a column
of $D$ at resonance. The vacuum-subtracted diagonal shift is the
transition correction for an isolated branch away from the qubit
crossing. At resonance with exchange $J$, use both eigenvalues of
$K_2$ and subtract $E_{000}^{(2)}$ from each. Equal diagonal shifts
$d$ give $d\pm|J|-E_{000}^{(2)}$. The two-level check should also
exclude additional resonant leakage levels or enlarge the block.

## Recommended implementation sequence

1. Establish family identity, label domains, overlap rules, indexed
   scalars and held spectral actions. Keep existing unindexed behavior.
2. Implement sector discovery and the block recurrence with the
   three-state test. Verify $HD=DK$, Hermiticity and $D^\dagger D=I$
   through each degree. Keep all ordinary operations on the quantum layer.
3. Resolve branches with explicit validity orders. Include delayed
   splitting, a remaining degeneracy, a complex coupling and a work limit.
4. Test observables, SW agreement and the device workflow. Include
   exact rational coefficients, declared adjoints and the formal-map probe.

The initial prototype rejected zero gaps. The implementation should
pass the degenerate tests before the public examples rely on it.
