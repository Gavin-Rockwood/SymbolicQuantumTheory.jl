# Algebraic Schrieffer–Wolff transformations

**Design and implementation status for E3 and E4.** One operation transforms a
Hamiltonian into a chosen frame. Schrieffer–Wolff (SW) chooses that
frame by cancelling selected transitions. A caller who already knows
the generator can use exactly the same transformation without solving
an SW problem.

The [current implementation](hamiltonian_transformations.md) supports
exact frames, expansions of supplied time-dependent generators and
static and harmonic SW through fourth order. The default solver uses
declared commutators. Supply `time` for harmonic drives, `basis` for
a complete finite eigenbasis or `occupation` for a static single-mode
calculation at selected source levels.

Start with the [two-mode target](#first-calculation), then review the
[frame convention](#one-frame-convention), [SW algorithm](#what-sw-has-to-solve)
and [delivery checklist](#delivery-and-acceptance).

## First calculation

Two independent oscillators exchange one excitation. All the information
for this calculation fits in their algebra. Here `g` has units of energy.
Use real symbolic parameters with a declared nonzero detuning.

~~~julia
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Mode begin
    @hermitian N
    @operator a create
    @adjoints begin
        a => create
    end
    @commutators begin
        [N, a] => -a
        [N, create] => create
        [a, create] => 1
    end
    @products begin
        create * a => N
    end
end

@variables Ea Eb g
x, y = Mode(:x), Mode(:y)
H0 = Ea * x.N + Eb * y.N
T = x.create * y.a
V = T + T'
Δ = Ea - Eb
facts = extend(Relations(), Assumption(Δ, Nonzero()))

sw = schrieffer_wolff(H0, V; parameter=g, order=2, relations=facts)
Heff = sw.effective_hamiltonian
Nx = transform(x.N, sw)
~~~

The solver derives $[H_0,T]=\Delta T$ and
$[T,T^\dagger]=N_x-N_y$. With $U=e^S$ the targets are

$$
\begin{aligned}
S &= \frac{g}{\Delta}(T-T^\dagger)+O(g^3),\\
H_{\rm eff} &= H_0+\frac{g^2}{\Delta}(N_x-N_y)+O(g^3),\\
U N_x U^\dagger &= N_x-\frac{g}{\Delta}(T+T^\dagger)
                 -\frac{g^2}{\Delta^2}(N_x-N_y)+O(g^3).
\end{aligned}
$$

The second-order generator vanishes here. Also test a diagonal
perturbation that forces $S_2\ne0$. These are formal identities on
the invariant finite-particle span. They assert neither convergence
nor boundedness on a Hilbert completion. No occupation cutoff, state
constructor, matrix enumeration or formal map is required.

## One frame convention

Use $i\hbar\dot\psi=H\psi$ and $\phi=U\psi$. Conjugating
$H-i\hbar\partial_t$ on a test ket gives

$$
U(H-i\hbar\partial_t)U^\dagger
=\underbrace{UHU^\dagger-i\hbar U\,\partial_t(U^\dagger)}_{\mathcal F_U(H)}
-i\hbar\partial_t.
$$

The product rule leaves the last derivative acting on the ket.
Differentiating $UU^\dagger=I$ gives the equivalent connection
$+i\hbar\dot U U^\dagger$. Set $\hbar=1$ by default.

| Intent | Call | Behavior |
| --- | --- | --- |
| Exact observable | `transform(A, W)` | Existing positional convention $W=U^\dagger$. Return $UAU^\dagger$. |
| Exact Hamiltonian | `frame_transform(H, W; derivative=dW, hbar=ħ)` | Existing call with $dW=\partial_t(U^\dagger)$. For known `U, dU` pass `U', dU'`. Omit the derivative for a static frame. |
| Exact rotating frame | `rotating_frame(H, F; time=t, hbar=ħ)` | Take $U=e^{itF}$, shift each harmonic using the commutator with $F$ and add $-\hbar F$ once. |
| Rotating-wave approximation | `rwa(Hrot; time=t, cutoff=0, report=true)` | Return retained and discarded harmonics. This is a separate approximation after rotation. |
| Supplied generator | `frame_transform(H; generator=S, parameter=g, order=2, time=t)` | Compute the polynomial for $U=e^S$ with the connection. Omit `time` for a static generator. |
| Supplied generator on an observable | `transform(A; generator=S, parameter=g, order=2)` | Conjugate only, even for a time-dependent observable. |
| Solved generator | `frame_transform(H0 + g*V, sw)` | Replay the frame with symbolic `g`. This must reproduce `sw.effective_hamiltonian` through the retained order. |
| Dressed drive or observable | `transform(A, sw)` | Reuse the solved generator. Keep cross-block matrix elements. |

Add the connection **once per total Hamiltonian**. In particular,
$\mathcal F_U(H+D)=\mathcal F_U(H)+UDU^\dagger$. For successive
frames check $\mathcal F_V(\mathcal F_U(H))=\mathcal F_{VU}(H)$,
including the derivative of the product. Only the Hamiltonian uses
the affine transformation. A density operator uses conjugation.

Retain `lie_transform(A, S; order=n)` for a specified commutator
depth. It allows general similarity transformations. A physical
generator-based frame requires $S^\dagger=-S$ at every retained
degree. An exact, order-zero rotation can be applied first through
the existing frame API. Do not truncate it as though it were small.

## Shared expansion by parameter degree

Represent $A(g)=\sum_{n=0}^p g^n A_n$ by an ordered tuple of
coefficients internally. Keep public operator values as `QExpr`.
Preserve endpoints, pairings, local algebra bindings and domain
requirements, including for a zero coefficient. Convolve products
in written order and drop degrees above $p$ as they are formed.
Preserve exact scalar arithmetic, including the factorials.

For the two-argument solve, `H0` and `V` are the coefficients at
degrees zero and one. A numeric `parameter` is substituted only
after solving. A symbolic parameter must be a single real variable
independent of those coefficients. The default remains symbolic `λ`.
The supplied-generator and replay APIs use a symbolic variable for
coefficient extraction. For a numeric solve replay with the stored
coefficient tuple, e.g. `frame_transform(H0, V, sw)`. A numeric
value alone cannot recover the degrees of an already evaluated sum.
Reject ambiguous input. A later `schrieffer_wolff(H; parameter=g, ...)`
can reuse the same polynomial extraction for higher-order drives.

For $S_0=0$ define $\operatorname{ad}_S A=[S,A]$. The frame operation
uses two series truncated by **total degree** in $g$.

$$
\begin{aligned}
\mathcal C_S(A)&=\sum_{k=0}^{p}
     \frac{\operatorname{ad}_S^k A}{k!},\\
\mathcal F_{e^S}(H)&=\mathcal C_S(H)
    +i\hbar\sum_{k=0}^{p-1}
     \frac{\operatorname{ad}_S^k\dot S}{(k+1)!}.
\end{aligned}
$$

The second series follows from $(\partial_t e^S)e^{-S}$.
At second order it includes $i\hbar[S_1,\dot S_1]/2$.
Dropping this commutator would silently assume that the generator
commutes with its time derivative.

Compute both sums with the same recurrence. Start with $B=A$ for
conjugation and $B=\dot S$ for the connection. At each step form
$B'_n=\sum_{j=1}^n[S_j,B_{n-j}]$. Stop when the minimum remaining
degree exceeds the target. Cache only within a calculation and
invalidate affected degrees when a new $S_n$ is installed. Bound
term creation and rewrite steps before distribution. Report the
exhausted budget and degree instead of returning a partial answer.

The initial time derivative acts on scalar coefficients with fixed
operators and a real time variable independent of $g$ and $\hbar$.
Use linearity, the ordered product rule and the adjoint rule.
Require a supplied derivative for explicitly moving operators or
bases. Leave unsupported time dependence unresolved and stop an SW
solve that needs it. No numerical differentiation is implicit.

## What SW has to solve

Let $D$ keep the chosen blocks, $O=1-D$ remove them, and
$\mathcal L_0 X=[H_0,X]-i\hbar\partial_t X$. Require $D(H_0)=H_0$
and fixed sectors preserved by $\mathcal L_0$. Set $D(S_n)=0$
to fix the freedom to rotate inside each block. Start at order one.

1. Ask the frame expansion for the coefficient $R_n$ of degree $n$
   using only the already solved $S_1,\ldots,S_{n-1}$.
2. Split $R_n=D(R_n)+O(R_n)$. Solve
   $\mathcal L_0 S_n=O(R_n)$ on the eliminated transitions.
   A zero right side needs only a typed zero generator.
3. Verify $S_n^\dagger=-S_n$, $D(S_n)=0$ and the generator equation
   with the original algebra rules and scoped assumptions.
4. Install $S_n$ and recompute the transformed coefficient. It must
   equal $R_n-\mathcal L_0 S_n=D(R_n)$. Check that every lower
   coefficient is unchanged and that the eliminated residual vanishes.
5. Return the Hamiltonian **from the shared frame calculation**.
   Projecting away an unsolved residual would hide an error. The
   effective Hamiltonian acts on the full original space.

For $H=H_0+gV$, $R_1=V$ and

$$
R_2=[S_1,V]+\tfrac12[S_1,[S_1,H_0]]
               +\tfrac{i\hbar}{2}[S_1,\dot S_1]
    =[S_1,D(V)]+\tfrac12[S_1,O(V)].
$$

The final equality uses the first-order equation. Use it as an
independent test of the general expansion. When $H$ has an input
coefficient $H_2$, add it to $R_2$.

### Finding transitions from an algebra

Begin with the existing `@commutators`, `@products` and `@adjoints`.
No extra declaration is needed for the oscillator example.

1. Normalize scalars, separate ordered words and collect coefficients.
   Keep the identity on its support. Match a declared commutator before
   expanding its two products. Use linearity and both product rules
   $[A,BC]=[A,B]C+B[A,C]$ and $[AB,C]=A[B,C]+[A,C]B$.
   Operators on disjoint system instances commute. Unknown pairs on
   the same system stay unknown.
2. For a word $T$, establish $[H_0,T]=\Delta T$ with a scalar
   $\Delta$ independent of the perturbation parameter. Prove the
   equality after collecting terms. For self-adjoint $H_0$ the
   adjoint partner has gap $-\overline\Delta$. Use those rules to add
   gaps of ordered products. An unresolved commutator gives no evidence
   for a zero gap.
3. Use one consistent word order for matching and residual checks.
   Apply local products and guarded exchanges until stable within
   budget. Never sort noncommuting factors by name. For the two-mode
   example, reduce $aa^\dagger$ to $N+I$ and $a^\dagger a$ to $N$.
   Cancel independent spectator identities only when support is kept.
4. When a word is a sum of transitions, write it explicitly as
   a sum of eigenoperators before solving. Later allow a supplied
   small family of eigenoperators and solve for its coefficients by
   exact scalar elimination. Verify reconstruction and every supplied
   eigenrelation. If the family fails to span the coupling, identify
   the uncovered word. Never fit a gap from sampled eigenstates.

The [algebraic exchange example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/algebraic_exchange.ipynb)
checks the resulting frame. Ordinary `simplify` resolves local brackets.
The SW and generator calculations also keep commutator operands
as a pair internally until the product rules expose those brackets.
In particular, with $T=x^\dagger y$ the second bracket reduces to

$$
[x^\dagger y,y^\dagger x]
=x^\dagger[y,y^\dagger]x+y^\dagger[x^\dagger,x]y
=N_x-N_y.
$$

This is the first test for the algebraic solver. It requires only
two local commutators, disjoint commutation and two product rules.
Avoid materializing the full distributed polynomial as the first step.

Use `QExpr` operands and the prepared local rules throughout.
The existing [exchange checks](../../src/quantum/formalisms/canonical/transformations/exchanges.jl)
and [coefficient collection](../../src/quantum/formalisms/canonical/transformations/coefficients.jl)
supply most of the word operations. Cache proven gaps by the full
unperturbed Hamiltonian, word, local bindings and facts for one solve.
`QExpr` equality alone ignores algebra bindings. Never transfer an
assumption between two instances just because the symbols print alike.

### Which transitions survive

| Input | Retained part $D$ | Behavior at resonance |
| --- | --- | --- |
| Omit `basis` and sector selection | Static zero-gap terms, including the full degenerate energy blocks | Keep a proved zero gap. An unknown gap needs evidence. |
| Supply `conserve=(Q1, Q2)` | Terms preserving all indicated quantum numbers | Eliminate a transition changing any one number only when its energy denominator is safe. |
| Supply `basis` and optional `blocks` | Existing positional block IDs in the chosen basis, with one block per state by default | Reject a nonzero cross-block coupling with zero gap, identifying the states to group. |

For `conserve` require mutually commuting, time-independent,
self-adjoint charges commuting with $H_0$. Classify each transition
by the verified scalar changes $[Q_j,T]=q_j T$. Changes add under
products. For example `conserve=(x.N + y.N,)` keeps exchange and
eliminates pair creation and annihilation. This allows a nearly
resonant process to stay inside a chosen sector without a numerical
threshold. If a desired elimination is exactly resonant, revise the
sector choice explicitly.

Check linearity on collected coefficients, idempotence, adjoint
closure, $D(I)=I$, $D(O(R))=0$ and preservation under $\mathcal L_0$
on the terms used. Apply the same sector policy at every order.
A generic filter on individual terms can violate these properties.
An explicit family of mutually orthogonal projectors resolving the
identity can later provide $D(A)=\sum_j P_j A P_j$.

### Gaps, assumptions and time dependence

- **Static scalar gap.** For an eliminated $cT$ use
  $S_n\supset(c/\Delta)T$ and pair it with its negative adjoint.
  Count each transition once. Collect exact cancellations before
  checking a denominator. A nonzero gap permits division but supplies
  no estimate of the expansion's accuracy.
- **Unknown gap.** Use `guarded_divide` and scoped `Nonzero` evidence,
  with equivalent opposite signs recognized. If the denominator remains
  unresolved, report the order, transition, gap and missing assumption.
  Never certify a Hamiltonian using a pending division. Preserve facts
  used in the result and verify the same hypotheses on replay.
- **Harmonic drives.** Keep $H_0$ and the operator words time independent.
  With the Fourier convention $e^{-ik\omega t}T$, the divisor is
  $\Delta-k\hbar\omega$. For the default driven split retain exact
  zero detuning in the combined energy and harmonic sectors. Adjoint
  pairs reverse both the gap and harmonic. Products add harmonic
  frequencies. Solve for a particular solution with zero homogeneous
  part. Arbitrary envelopes and moving sectors need a different solver.
- **Selected occupations.** A static single-mode solve starts at
  `occupation.levels` and applies $V$ through the requested degree.
  Compute the energies and all nonzero transition amplitudes by
  acting on kets from `occupation.basis`. Use the finite matrix
  recurrence on these levels with the gaps $E_m-E_n$. The requested
  sources include all virtual paths of the retained orders. Results
  on the extra levels are subject to the finite boundary.
- **Future unrestricted occupation solver.** Write a transition as
  $T_{\mathbf s}f(\mathbf N)$ with all diagonal factors on the right.
  Use $F(\mathbf N)T_{\mathbf s}=T_{\mathbf s}F(\mathbf N+\mathbf s)$.
  For $H_0=E(\mathbf N)$ the divisor on a source state is
  $E(\mathbf n+\mathbf s)-E(\mathbf n)-k\hbar\omega$.
  Check it only where the transition acts and include the shift when
  taking adjoints. Require a proof on the entire declared source
  domain or a retained sector covering each resonance. A few finite
  samples cannot justify global division. Keep noncentral gaps out of
  the scalar solver.

## Package integration

Keep these methods in `quantum/formalisms/canonical/transformations/`.
The shared `QExpr` type, formal maps and `@algebra` syntax can stay
unchanged. Work under the [quantum execution contract](formalisms.md#quantum-execution-contract).

| Location | Responsibility |
| --- | --- |
| `frames.jl` | Public exact and truncated Hamiltonian and observable transformations, compatible pairings, one connection term. |
| `series.jl` | Ordered coefficient operations, degree budgets, scalar derivatives and the common nested commutator recurrence. |
| `schrieffer_wolff.jl` | Existing public result and entry point, order loop, sector checks, residual verification and replay. |
| `transitions.jl` | Operator word decomposition, gap and charge proofs, adjoint pairing and scalar gap solution. |
| `finite_sw.jl` | Explicit finite selection, matrix elements, state block IDs, diagonal gap solve and reconstruction in the declared basis. |
| `harmonics.jl` and `rotating_frames.jl` | Signed harmonic decomposition, exact rotations and explicit frequency filtering. |
| `driven_sw.jl` | Harmonic commutators, time derivatives, detunings and resonant sectors. |
| `occupation_sw.jl` | Single-mode virtual transitions and energy differences at each source. |

Use the same degree recurrence for ordered expressions and finite
coefficient matrices. Only multiplication, commutators, zeros,
normalization and coefficient checks need representation-specific
methods. The finite solver should keep solved coefficient matrices for
reuse within a calculation. Convert back to bound dyads at the public
boundary. Never call `operator_matrix`, enumerate a basis, generate a
formal map or diagonalize as an automatic recovery for an unknown gap.

Preserve `SchriefferWolffResult` and the fields `generator`,
`effective_hamiltonian`, `generator_coefficients`,
`hamiltonian_coefficients`, `parameter`, `order`, `discarded_order`,
`blocks`, `basis` and `relations`. Coefficient `n` of the generator is
at index `n` and coefficient `n` of the Hamiltonian is at `n+1`. A
symbolic solve needs no basis. The result stores the chosen charges
and scoped relations and exposes replay through `frame_transform`.
The solver checks residuals internally. The result also stores
`occupation`, `time` and `hbar`. The first discarded degree
gives no norm bound.

## Delivery and acceptance

Steps 1–6 are implemented for the scopes above. The [frame tests](../../test/quantum/canonical/frames.jl),
[finite and two-level checks](../../test/quantum/canonical/schrieffer_wolff.jl)
and [algebraic tests](../../test/quantum/canonical/transitions.jl) cover the
two representations and their agreement. [Driven tests](../../test/quantum/canonical/driven_sw.jl)
compare against a static solve after an [exact rotation](../../test/quantum/canonical/rotating_frames.jl).
[Occupation tests](../../test/quantum/canonical/occupation_sw.jl)
cover forbidden ladder actions and resonances at successive degrees.

| Step | Deliverable | Required checks |
| --- | --- | --- |
| 1 | Consolidate [exact frames](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/hamiltonian_frames.ipynb) and conventions. | For $U=e^{i\omega t Z/2}$ obtain $\hbar(\omega_0-\omega)Z/2$ from $\hbar\omega_0 Z/2$. Check a noncommuting pair of successive frames, the inverse change, and a drive transformed separately. |
| 2 | Add ordered coefficients and the shared frame expansion. | Compare every degree through three against directly multiplying the Taylor series for $U$, $H$ and $U^\dagger$. Include $S_2\ne0$, $[S_1,\dot S_1]\ne0$, a zero generator and exhausted budgets. |
| 3 | Migrate [finite SW](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/dispersive_pair.ipynb) and observables to the same calculation. | Preserve all existing first- and second-order tests, symbolic nonzero facts, numerical replay and a resonance first appearing at second order. Independently conjugate small matrices without projecting away residuals. |
| 4a | Derive both two-mode commutators from the prepared algebra. | Resolve local pairs before distribution. Reverse the order of disjoint factors. Check an unrelated algebra instance and an unknown commutator. |
| 4b | Solve the two-mode example in `algebraic_exchange.ipynb` through degree two. | Require the three formulas above with no basis. Test missing denominator evidence and exact degeneracy. Compare with exact fixed-total-number sectors, including vacuum and one excitation. |
| 5 | Add retained charges and higher orders in `retained_exchange.ipynb`. | Preserve exchange while removing pair creation. Test a newly generated resonance. Compare orders one through four with a solvable two-level model and verify lower orders are unchanged. |
| 6 | Add `driven_sw.ipynb` and then `dispersive_kerr.ipynb`. | Check both signs of the drive frequency, the static limit, exact resonance and a vanishing source transition. Test a Kerr denominator with a root outside and inside the allowed domain. |

For every SW example, compare the result with replay of the **same**
frame on the input Hamiltonian, and compare an observable with a
separate direct calculation. Require Hermiticity and two-sided
unitarity through the retained degree on finite fixtures. Test that
unknown identities or exhausted budgets cannot silently erase a term.
Track warm allocations and term counts for the algebraic pair as the
requested order increases. Run the full suite, method ambiguity check
and fresh notebook kernels before marking each step complete.

### Earlier implementations to consult

The V1 [frame series](../../V1/src/calculus/frames.jl),
[block checks](../../V1/src/perturbation/blocks.jl),
[eigenoperator solver](../../V1/src/perturbation/generator_solvers.jl)
and [harmonic solver](../../V1/src/perturbation/solvers/harmonic.jl)
provide reference cases. Recheck signs, assumptions and source
domains directly against the equations above. Keep the current
[finite solver tests](../../test/quantum/canonical/schrieffer_wolff.jl)
as compatibility tests during the migration.
