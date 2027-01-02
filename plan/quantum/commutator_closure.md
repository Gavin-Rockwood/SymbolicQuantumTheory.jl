# Exact exponential conjugation by commutator closure

**Phase 4 supports moving generators that commute with their derivatives.** The [closure notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_closure.ipynb) and [frame guide](../../docs/guide/frames.md) also cover spin rotations and oscillator squeezing. Exact differentiation of a noncommuting exponential is deferred to symbolic differentiation of `QExpr`. This work extends [Hamiltonian transformations](hamiltonian_transformations.md) and follows the [quantum execution contract](formalisms.md#quantum-execution-contract).

~~~julia
@variables t θ ω
U = exp(im * ω * t * Qubit.N)
simplify(U * Qubit.N * U')                 # Qubit.N

S = -im * θ * Spin.Z / 2
commutator_closure(S, Spin.X).matrix        # [0 -θ; θ 0]
~~~

These examples assume declared algebras named `Qubit` and `Spin`. Here $t,\omega,\theta$ are real, $\hat N$ and $\hat Z$ are Hermitian, and the spin algebra supplies $[Z,X]=2iY$ and $[Z,Y]=-2iX$. With those declarations, `simplify(exp(S) * Spin.X * exp(-S))` gives $\cos(\theta)X+\sin(\theta)Y$. Neither calculation needs a state, a Hilbert-space dimension, a matrix representation of the physical system or a Taylor cutoff.

## What counts as success?

For $U=e^S$ and $S^\dagger=-S$, set $D(B)=[S,B]$. Introduce a scalar $s$ for the derivation. It is independent of physical time.

$$
B(s)=e^{sS}Ae^{-sS},\qquad B(0)=A,\qquad \frac{dB}{ds}=D(B).
$$

We want $B(1)$. There are two distinct questions.

1. Can we exhibit finitely many operators containing $A$ in their linear span and prove that commuting any of them with $S$ stays in that span?
2. Can we express $B(1)$ in the package's exact scalar vocabulary?

A terminating series answers both immediately. A rotation has an infinite series and still answers both. A larger closed system may answer only the first. Failure to find a relation within the search budget says nothing about whether one exists.

Expose the first answer through `commutator_closure`. The exponential solver uses the same search and answers the second question separately. Keep the original conjugation intact when either step is inconclusive. Never insert a truncated series, numeric eigensolve, projected basis or inferred nonzero assumption. Invalid inputs, contradictory declarations and incompatible endpoints remain errors.

## Public inspection

Export `commutator_closure(S, A; relations=Relations(), max_steps=1000, max_terms=4096)` and `CommutatorClosureResult`. The argument order follows `commutator(S, A)`. Supply the generator itself, before exponentiation. The search works with any admissible generator because taking a commutator alone needs no unitarity assumption.

~~~julia
@variables θ
S = -im * θ * Spin.Z / 2
result = commutator_closure(S, Spin.X)
result.status        # :closed
result.operators     # (Spin.X, Spin.Y)
result.matrix        # [0 -θ; θ 0]
result.coordinates   # [1, 0]
~~~

Read the first column as $[S,X]=\theta Y$ and the second as $[S,Y]=-\theta X$. The coordinates reconstruct the input $A=X$. This result is useful for studying operator dynamics even if the caller never evaluates an exponential.

| Field | Meaning |
| --- | --- |
| `status` | `:closed` when every required relation is proved, otherwise `:inconclusive`. |
| `operators` | Ordered tuple of operators in the verified span, or candidates discovered so far on an inconclusive search. The tuple need not be minimal or linearly independent. |
| `matrix` | Exact scalar matrix with column $j$ representing $[S,B_j]$. Available only for a verified closure. |
| `coordinates` | Exact scalar vector representing $A$ in the same order. Available only for a verified closure. |
| `reason` | `nothing` on success. On an inconclusive search, identify the stopping condition, for example `:max_steps`, `:max_terms`, `:unresolved_domain` or `:unsupported_form`. |

Return `nothing` for both matrix and coordinates on an inconclusive result. An unexamined column must never look like a zero commutator. For a proved zero input, return a closed empty span, a $0\times0$ matrix and an empty vector. Keep original endpoints when simplifying the corresponding zero operator.

Print a short status and operator count, including the reason when the search stopped. For small closed systems, show the ordered operators and matrix together in notebooks. Keep caches and rewrite state private. Ordinary `simplify` returns an expression as before and need not allocate a public report on its fast paths.

## Where the code belongs

Load the shared algorithms after shared expressions and algebras and before any formalism in [the package entry point](../../src/SymbolicQuantumTheory.jl). Start with a single algorithm file. Split the scalar solver when the second independent case needs it.

~~~text
src/quantum/
  algorithms/
    algorithms.jl                     include order
    commutator_closure.jl              bounded search and verification
    recurrences.jl                     direct chains and exact elimination
    exponential_action.jl              independent blocks, finite series and rotations
    recurrence_action.jl               exact solutions for supported recurrences
  formalisms/canonical/
    operator_functions/exp.jl          identify a conjugation and recover its generator
    transformations/
      transitions.jl                  existing ordered words and commutator rules
      conjugation.jl                  canonical algebra operations used by the search
      frames.jl                        unitary checks and frame convention
~~~

The shared algorithm takes a calculation context, a generator and an operand. The context supplies normalization, a bracket, exact scalar reduction, decomposition into terms and reconstruction. Use Julia dispatch on the context. The search must work in a small test algebra with canonical mechanics absent. Keep concrete word types, prepared rules, endpoint validation, differentiation and adjoint handling in the formalism. A formalism opts in by supplying these operations. Core has no dependency on the search.

Reuse [the canonical commutator implementation](../../src/quantum/formalisms/canonical/transformations/transitions.jl). Its local context already caches ordered terms and brackets. Its gap calculation recognizes a single operator word reproduced by a commutator. Factor out a neutral operation for that test so a non-eigenoperator can continue to the closure search. Leave the SW-specific missing-gap diagnostic in the SW caller. Avoid catching arbitrary exceptions or matching error text to decide whether a search failed.

Keep [harmonic decomposition](../../src/quantum/formalisms/canonical/transformations/harmonics.jl), the [RWA cutoff](../../src/quantum/formalisms/canonical/transformations/rotating_frames.jl) and [perturbative frame coefficients](../../src/quantum/formalisms/canonical/transformations/series.jl) separate. Exact closure can share their brackets. An exact resummation must never change a requested perturbation order or choose which transitions to eliminate.

## Search and solve

### 1. Recognize a valid conjugation

In the [operator function reduction loop](../../src/quantum/formalisms/canonical/operator_functions/actions.jl), try an exact conjugation before the [opaque function return](../../src/quantum/formalisms/canonical/simplification/entrypoints.jl). Preserve established zero, eigenstate and declared action rules. Return immediately for products without a candidate pair. Keep construction of `exp` and multiplication cheap.

- Match a contiguous product `exp(S) * A * exp(-S)`. The middle can be a sum or multiple ordered factors because multiplication flattens. Verify the inverse relation under the active algebra and local facts. Handle both held and propagated adjoints. Prefer the innermost proved pair and preserve every surrounding factor.
- For `U * A * U'` establish $S^\dagger=-S$ before identifying the adjoint with the inverse. A literal inverse pair also permits a formal similarity transform for a general $S$. That alone cannot establish unitarity for the frame API.
- Check compatible endomorphisms, system bindings, pairings, support and domain obligations. Preserve spectator identities and the original support even for a scalar correction or zero result. Disjoint factors commute only as allowed by the formalism. A declared formal boson relation does not prove boundedness, convergence or a full-space analytic identity.
- Compute brackets on the generator and middle operand. Do not recursively simplify the original exponential pair while computing its bracket.

For an adjacent inverse pair the middle operand is the identity on the generator's support. Return that identity with the same endpoints. In a longer product such as $U A U^\dagger B$, leave $B$ on the right. Test $U A V^\dagger$ with two unrelated unitaries as a negative control. Do not infer that two parameterized operators are inverses because their printed names match.

### 2. Try inexpensive identities first

Compute $C_0=A$ and $C_{j+1}=D(C_j)$ using the prepared rules. Test the whole expression before splitting sums so exact cancellations can help.

| Proof | Exact answer at $s=1$ | First regression |
| --- | --- | --- |
| $C_1=0$ | $A$ | $e^{i\omega tN} N e^{-i\omega tN}=N$ |
| $C_1=\lambda A$ | $e^\lambda A$ | $[N,a]=-a$ gives $e^{-i\omega t}a$ |
| $C_m=0$ | $\sum_{j=0}^{m-1} C_j/j!$ | $S=\alpha a^\dagger-\bar\alpha a$ gives $a-\alpha I$ |
| $D(X)=\theta Y,\ D(Y)=-\theta X$ | $\cos(\theta)X+\sin(\theta)Y$ | $S=-i\theta Z/2$ |

When extracting a scalar multiple, verify the reconstructed equality. Never divide by an unknown coefficient. Use exact integer and rational arithmetic and the [existing scalar rules](../core/exact_scalars.md) for held exponentials, sines and cosines. Handle a sum of eigenoperators term by term when each term is certified. Only replace a matched pair once its entire result is known.

### 3. Build a finite invariant span

Start with the normalized operator words of $A$. For each new word $B_j$, compute and collect $D(B_j)$ once. Append unseen words in deterministic order, including the identity when it occurs. Store intermediate columns sparsely. When the queue empties, materialize a scalar matrix $M$ within the storage budget and input coordinates $a$ with

$$
A=\sum_j a_j B_j,\qquad D(B_j)=\sum_i M_{ij}B_i,\qquad
B(1)=\sum_i (e^M a)_i B_i .
$$

Column $j$ contains the image of $B_j$. Verify the input and every column by reconstruction in the same rule scope. The words need only span the calculation. Redundancy is harmless. Distinct syntax does not establish linear independence. This matrix acts on operator coefficients. In the Pauli example, ordered as $(X,Y)$, it is

$$
M=\begin{pmatrix}0&-\theta\\\theta&0\end{pmatrix},\qquad
a=\begin{pmatrix}1\\0\end{pmatrix}.
$$

An alternative search uses the sequence $A,D(A),D^2(A),\ldots$ directly. It can close even if following individual words grows indefinitely. After the simple cases, try a short recurrence $C_m=\sum_{j<m}r_j C_j$ using exact elimination on collected coefficients. Only pivot on established nonzero values, and verify the recurrence by substitution. Unknown pivots may prevent discovery. They never justify a conditional rewrite.

### 4. Solve only supported systems

Start with zero, terminating chains, diagonal actions and two-operator rotations. Handle independent blocks separately. Factor out a common scale before solving a rotation so that $\theta=0$ works by substitution. For example, if $M=\theta J$ and $J^2=-I$, use $e^M=I\cos\theta+J\sin\theta$. This avoids division by $\theta$. Later extend to repeated roots, coupled blocks and other verified recurrences where the scalar representation supports them.

For each new solver, check the proposed coefficient vector $c(s)$ against $c(0)=a$ and $c'(s)=Mc(s)$, including degenerate values. Use proved identities or verified templates. Numerical sampling is useful in tests and cannot authorize a symbolic rewrite. Keep an unresolved matrix exponential internal until there is a useful public representation for it.

#### What Phase 2 verifies

The [shared solver](../../src/quantum/algorithms/exponential_action.jl) separates independent blocks of the commutator matrix. For a block of size $n$, it can sum the chain exactly when a power $M^k a$ vanishes for $k\leq n$. It returns the polynomial only after verifying that zero. A two-dimensional antisymmetric block uses the rotation formula directly.

The [exchange example](hamiltonian_transformations.md#an-independent-check-for-two-coupled-modes) needs one additional idea. Its four operator words include the conserved total occupation as well as a rotation. Given a candidate factorization $M=\phi J$, verify $J^3a=-Ja$. On this input the solution is

$$
c(s)=a+\sin(s\phi)Ja+(1-\cos(s\phi))J^2a.
$$

At $s=0$ the two corrections vanish. Differentiating gives $\phi(\cos(s\phi)Ja+\sin(s\phi)J^2a)$, which equals $Mc(s)$ by the verified relation. Thus $a+J^2a$ stays fixed while the remaining components rotate. For exchange, $\phi=2\theta$. The formula remains valid at zero angle.

The search tries the nonzero entries of the block and twice those entries as scales, allowing factors $0,\pm1,\pm2,\pm1/2$. It verifies each entry by multiplication. A missing factorization, an unsupported block or a work limit leaves the complete product symbolic. Use exact or symbolic coefficients during the proof and substitute floating-point values afterwards. The canonical implementation can also rotate disjoint factors separately when every generator word acts on a single system.

#### What Phase 3 verifies

The [direct search](../../src/quantum/algorithms/recurrences.jl) keeps successive commutators together. For example, suppose

$$
D(X)=Y+Z,\qquad D(Y)=XP,\qquad D(Z)=-XP-X,\qquad D(P)=0.
$$

Following $Y$ and $Z$ separately introduces products with higher powers of $P$. Commuting the whole sum gives $D(Y+Z)=-X$. The public result can therefore use $(X,Y+Z)$, with coordinates $(1,0)$ and matrix $\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$. The two columns give an exact rotation. The [canonical tests](../../test/quantum/canonical/commutator_closure.jl) also check cancellation of undeclared cross commutators while a known contribution survives.

The search collects each commutator into a vector of coefficients. It eliminates a column only with a provably nonzero pivot, checks the residual on every row and reconstructs the final commutator in the original algebra. Earlier columns refer directly to the next stored commutator. A short exploratory chain can use up to four images while the word search grows. After an unsupported word, the fallback can use up to eight images if a chain has not yet been tried. Both paths share the step counter and work allowance. A stopped search makes no claim that the family is infinite.

For a verified matrix $M$, the [scalar solver](../../src/quantum/algorithms/recurrence_action.jl) can remove a common shift $\mu$ and solve for $D=M-\mu I$. Multiplying the result by $e^\mu$ restores the original shift. The following formulas apply on the starting vector $a$.

| Verified relation | Solution for $e^D a$ |
| --- | --- |
| $D^m a=0$ | The finite sum through degree $m-1$. This covers a repeated root after shifting. |
| $D^2 a=q^2 a$ | $\cosh(q)a+\sinh(q)Da/q$ |
| $D^2 a=-q^2 a$ | $\cos(q)a+\sin(q)Da/q$ |
| $D^3 a=vDa$ with $v\ne0$ | Leave $a-D^2a/v$ fixed and apply the quadratic formula to $D^2a/v$. |

Each divided expression requires a proved nonzero divisor. Symmetric and antisymmetric pairs can factor out the parameter before solving, so squeezing and rotation remain valid at zero without assumptions. For a triangular example with $D(X)=Y$ and $D(Y)=\delta Y$, the result at known nonzero $\delta$ is $X+(e^\delta-1)Y/\delta$. With no fact about $\delta$, the product stays symbolic. Substituting $\delta=0$ into the original expression gives $X+Y$ from the terminating chain.

## Apply the same result to frames

Use one forward unitary $|\psi_{\rm rot}\rangle=U|\psi_{\rm lab}\rangle$. The existing positional calls take the inverse, so `transform(A, U')` computes $UAU^\dagger$. Preserve that API. For an explicit exponential, check the generator locally before the ordinary unitarity path attempts to interpret an unresolved function. Keep the current validation for general unitaries. Preserve a valid held product on inconclusive closure. Lack of evidence for unitarity still prevents an explicit frame change.

The [property check](../../src/quantum/formalisms/canonical/simplification/joint_properties.jl) recognizes exponentials before calling [domain resolution](../../src/quantum/formalisms/canonical/simplification/joint.jl) on a whole operator function. On a single system the old route called `interpret_canonical` on the held exponential. The [exponential rules](../../src/quantum/formalisms/canonical/operator_functions/exp.jl) check the operand's domain and boundedness and use a local unitarity proof. A formal commutator identity alone does not grant full-space unitarity.

The [frame article](../../docs/guide/frames.md) now uses the exponential directly. The [regression tests](../../test/quantum/canonical/commutator_closure.jl) verify the following for symbolic $t$.

~~~julia
U = exp(im * ω * t * Qubit.N)
dU = im * ω * Qubit.N * U
H = 101Qubit.N
simplify(transform(H, U'))                              # 101 N
simplify(frame_transform(H, U'; derivative=dU'))         # (101 - ω) N
~~~

The positional call uses $UHU^\dagger-i\hbar U\,\partial_t(U^\dagger)$. The explicit derivative is the derivative of the supplied second argument. For this example $U\dot U^\dagger=-i\omega N$ by adjacent inverse cancellation.

The [generator interface](../../src/quantum/formalisms/canonical/transformations/frames.jl) accepts $S$ directly. For $S=i\omega t N$ with $\hbar=1$, the [frame tests](../../test/quantum/canonical/frames.jl) check these equivalent calculations.

| Call | Result |
| --- | --- |
| `transform(H; generator=S)` | $101N$ |
| `frame_transform(H; generator=S, time=t)` | $(101-\omega)N$ |
| `frame_transform(H; generator=S, derivative=im*ω*Qubit.N)` | $(101-\omega)N$ |

Supply either `time` for differentiation at fixed operators or `derivative` for a known $\dot S$. Omitting both selects static conjugation. The exact calculation validates anti-Hermiticity and checks $[S,\dot S]=0$ under the active algebra and local facts. A generator of the form $S=f(t)G$ has this property for any fixed $G$. With $f(t)=it^2$, for example, the Hamiltonian correction is $-2\hbar tG$.

### Where the generator derivative enters

For an ordinary observable the calculation is $e^S A e^{-S}$ even if $S$ depends on time. The derivative enters when transforming the Schrödinger equation. In the lab frame it reads $(H-i\hbar\partial_t)\psi=0$. With $\phi=e^S\psi$, the transformed equation reads

$$
e^S(H-i\hbar\partial_t)e^{-S}\phi
=(H_{\rm frame}-i\hbar\partial_t)\phi=0.
$$

The same exponential conjugation now acts on the entire differential operator. By the product rule, $[S,\partial_t]\phi=S\dot\phi-\partial_t(S\phi)=-\dot S\phi$. The first bracket is therefore $[S,H]+i\hbar\dot S$. All further brackets involve ordinary operators. Writing $D(A)=[S,A]$ gives

$$
H_{\rm frame}
=H+D(H)+\frac{D^2(H)}{2!}+\cdots
+i\hbar\left(\dot S+\frac{D(\dot S)}{2!}+\frac{D^2(\dot S)}{3!}+\cdots\right).
$$

This explains the shifted factorials in [the existing series implementation](../../src/quantum/formalisms/canonical/transformations/series.jl). The first bracket has already supplied $\dot S$. Applying the ordinary conjugation formula directly to $\dot S$ would give coefficient $1$ for $[S,\dot S]$ where the equation requires $1/2$.

The same correction can be written as an integral. The dummy parameter $s$ scales the generator at a fixed physical time.

$$
i\hbar(\partial_t e^S)e^{-S}
=i\hbar\int_0^1 e^{sD}\dot S\,ds
=i\hbar\sum_{k\ge0}\frac{D^k(\dot S)}{(k+1)!}.
$$

Phase 4 uses only the commuting case of this identity. The correction then reduces to $i\hbar\dot S$ and the existing conjugation solver handles $H$. If commutation is disproved or undecidable, the exact generator call raises an error. The caller can still supply the inverse unitary and its derivative or request the generator series with `parameter` and `order`. General operator differentiation and time-ordered evolution remain separate work.

## Limits and delivery

Use the existing rewrite budget for successful rewrites and a separate bounded allowance for exploration. Bound bracket work, expanded terms, candidate words and recurrence depth across the entire call. Charge intermediate expansions as well as final terms. Keep caches local to one algebra binding and relation scope. On a search limit, discard partial work and preserve the expression. Report genuine errors through the existing API. Measure first-call compilation, warm runtime and allocations separately for an ordinary product, a successful closure and an inconclusive search.

| Phase | Deliverable | Acceptance |
| --- | --- | --- |
| 1. Exponential pairs (implemented) | Public closure inspection, bounded word search, canonical bracket adapter, local exponential validation, inverse cancellation, commuting and single-gap cases | Inspect the two Pauli columns and reconstruct the input before adding a rotation solver. Test a forced budget stop with no matrix. The frame article runs for symbolic time with no basis expansion. The shared layer loads without canonical mechanics. |
| 2. Terminating chains and rotations (implemented) | Exact finite series and rotation templates | Check displacement, both Pauli rotation directions, zero angle, two commuting systems and the [two-mode exchange rotation](hamiltonian_transformations.md#an-independent-check-for-two-coupled-modes). |
| 3. Recurrences and limits (implemented) | Exact dependence checks and supported scalar block solutions | Include cancellation across words, unknown pivots, closed but unsupported systems, and growing chains. Prove that no approximate result leaks into `simplify`. |
| 4. Commuting moving generators (implemented) | Exact conjugation plus $i\hbar\dot S$ after a commutation check | Compare scalar differentiation with a supplied derivative, verify nonlinear phase and spectator matrices, check agreement with the fourth-order series and reject unproved commutation on the exact path. |

For each phase, add a short qualified-name notebook or extend an existing one. Cross-check finite examples against direct matrix conjugation at several parameter values. Test unbounded examples algebraically, since a finite oscillator cutoff changes its commutator. Exercise contradictory rules, mismatched spaces, withheld domain facts, repeated simplification, and the same syntax under different local relations. Keep the [operator functions](../../test/quantum/canonical/operator_functions.jl), [frames](../../test/quantum/canonical/frames.jl), [rotations](../../test/quantum/canonical/rotating_frames.jl) and [SW](../../test/quantum/canonical/schrieffer_wolff.jl) suites green.

**Inspection tests.** For every closed example, reconstruct $A$ and each commutator from the public fields and compare them with direct algebraic reductions. Include a closed system without a supported exponential solver. Its public status remains `:closed` while `simplify` keeps the exponential product. Show this distinction in the first notebook.

## Phase 1 performance

I measured `simplify` with Julia 1.13.2 at `-O0`, using the same three expressions in order before and after the change. Here `U = exp(im * ω * t * Q.N)`, `Q.N` is Hermitian with eigenvalue `n` on `Q.z(n)`, and the algebra gives no rule for `[N, X]`. Warm figures are per call over 50 repetitions after four warmups. The first call for each expression shares compilation with earlier rows.

| Expression | Before, warm | Phase 1, warm | Phase 1, first call | Compilation in first call |
| --- | ---: | ---: | ---: | ---: |
| `Q.N * Q.z(1)` | 6.4 μs, 6,720 B | 7.1 μs, 6,720 B | 329 ms | 329 ms |
| `U * Q.N * U'` | 142 μs, 112,688 B | 149 μs, 115,344 B | 733 ms | 730 ms |
| `U * Q.X * U'` | 145 μs, 112,688 B | 737 μs, 367,376 B | 80 ms | 78 ms |

The second row now returns `Q.N`. The third row still returns the original product. Its additional cost comes from trying to establish a relation. Recheck that case when extending the search in Phase 2. These local measurements give a baseline for comparison, and timings will vary with compilation settings and machine load.

## Phase 2 performance

The same three cases used 6,720 B, 115,344 B and 367,376 B per warm call, unchanged from Phase 1. The inconclusive case averaged 732 μs. I also timed the new calculations in a fresh process in the order shown, with the same Julia settings, four warmups and 50 repetitions. The input expressions were built before timing.

| Calculation | Warm time | Warm allocation | First call | Compilation in first call |
| --- | ---: | ---: | ---: | ---: |
| Rotate $X$ by $\theta$ about $Z$ | 1.85 ms | 2.14 MB | 1.74 s | 1.73 s |
| Transform $N_x+N_y+gB+\Delta C/2$ by $e^{\theta K}$ | 24.45 ms | 19.31 MB | 1.37 s | 1.30 s |
| Displace $a$ by a real symbolic amplitude | 1.50 ms | 1.59 MB | 86.4 ms | 82.1 ms |

The [two-mode exchange](hamiltonian_transformations.md#an-independent-check-for-two-coupled-modes) calculation is the most expensive of these examples. Profile the repeated bracket and coefficient work before increasing the search allowance.

## Phase 3 performance

Using the same Julia settings and repetition counts, a ket action used 6,720 B, a commuting exponential pair used 115,344 B and a conjugation with an unknown bracket used 367,376 B. The last case took 748 μs after warmup. The two-mode exchange example took 24.76 ms and allocated 19.31 MB.

I measured these two new cases together in a fresh process. The first follows $A$ through $D(A)=B+C$ and $D(B)=-D(C)=AP$. The second uses the [squeezing generator](../../docs/guide/frames.md#exact-squeezing) with symbolic $r$.

| Calculation | Warm time | Warm allocation | First call | Compilation in first call |
| --- | ---: | ---: | ---: | ---: |
| Cancellation in the second commutator | 2.35 ms | 2.67 MB | 1.36 s | 1.35 s |
| Squeeze a single oscillator | 4.89 ms | 3.68 MB | 608 ms | 594 ms |

## Phase 4 performance

For $H=101N$, $S=i\omega tN$ and $\hbar=1$, both calls below returned $(101-\omega)N$. I built the inputs before timing, ran the generator call first, then the positional call in the same Julia 1.13.2 process at `-O0`. The second call shares compiled code with the first. Each warm result averages 50 repetitions after four warmups.

| Calculation | Warm time | Warm allocation | First call | Compilation in first call |
| --- | ---: | ---: | ---: | ---: |
| `frame_transform(H; generator=S, time=t)` | 5.38 ms | 5.85 MB | 3.91 s | 3.89 s |
| `simplify(frame_transform(H, U'; derivative=dU'))` | 9.31 ms | 11.80 MB | 485 ms | 466 ms |
