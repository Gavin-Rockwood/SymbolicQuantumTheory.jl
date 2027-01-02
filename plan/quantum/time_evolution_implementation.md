# Compiling time evolution for repeated pulse calculations

**Status** — A1–A5, B1–B4 and C1–C3 implemented. The [smooth pulse example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compiled_pulse_integrals.ipynb)
checks a pulse lasting 1.25 cycles against independent quadrature
and replays its saved YAML recipe.
The [I/Q example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/interaction_picture_iq.ipynb) checks
fourth-order Magnus against direct lab-frame integration.
The [transmon benchmark](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb) compares
nine workflows across 100 amplitude updates with direct evolution,
cached identical gates and seven charge-reference checks.
The [polynomial harmonics example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/polynomial_harmonics.ipynb)
checks the zero-frequency branch and a fractional-cycle gate against
an independent antiderivative. The [Floquet example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/floquet_magnus.ipynb)
checks fractional-cycle gates at orders one through four against an
exact rotating-frame calculation. The [van Vleck example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/van_vleck.ipynb)
compares the two periodic frames. The [driven SW gate](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/driven_sw_gate.ipynb)
checks convergence and the effect of both endpoint transformations.
The [Fer example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/fer.ipynb) checks an ordered product
of exponentials against direct integration. The [commutator-free example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_free.ipynb)
compares second- and fourth-order steps. The [phase-jump example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/gate_subdivision.ipynb)
checks fixed and adaptive gate subdivision at a known switching time.
This plan sets the SQT delivery order for
[gate prediction in QD](qd_sequences.md). It does not require a QD migration.

Given $H(t)=\sum_j f_j(t)B_j$, compute the operator products and
commutators once. Integrate a shared set of scalar functions and assemble
$\sum_k c_k B'_k$. For Dyson this sum includes the identity. For Magnus
it is the generator and a gate requires one final exponential per interval.
An amplitude sweep with a fixed shape, carrier and duration should need
**zero additional scalar solves** when the amplitude factors out.

| Delivery | Depends on | Evidence required before moving on |
|---|---|---|
| A1–A3 | Existing held integrals and matrix compiler | A smooth pulse at arbitrary endpoints, verified coefficients and a measured amplitude sweep with no repeat solves |
| A4–A5 | A1–A3 | Fourth-order I/Q comparison, saved recipe replay and an accuracy versus time benchmark |
| B1–B2 | A and existing harmonic decomposition | Exact one-cycle coefficients and correct fractional-period propagation |
| B3–B4 | B1 and frame machinery | Residuals by degree and physical gate comparisons with endpoint dressing |
| C1–C2 | A4 for Fer, fixed-matrix assembly for commutator-free steps | Independent order and convergence checks |
| C3 | A3 and a callable single-step method | Error estimates checked against direct evolution and a bounded failure path |

The rows give the planned delivery order. If a long pulse fails the A5
convergence check, bring the fixed partition from C3 forward and compare
it with the single-interval result before proceeding.

## Target workflow

Load the optional solver with `import SciMLBase, OrdinaryDiffEqTsit5`
to enable the `integrator` option for held scalar integrals.
Here `D` and `X` are fixed operators on the supplied space and the input
Hamiltonian is already in angular frequency units.

```julia
using SymbolicQuantumTheory
using Symbolics: @variables
@variables t A
a, b = 0.37, 19.83
σ, ω, φ = (b - a) / 4, 2π * 5.13, 0.42
G = exp(-((t - (a + b)/2) / σ)^2 / 2) - exp(-2)
H = D + A * G * cos(ω*t + φ) * X

U = propagator(H, (a, b); time=t, hbar=1)
Ω = magnus(U; order=2, generator=true)
Ω = evaluate_integrals(Ω)
gate = compile(exp(Ω), spaces, operators;
    free_parameters=[A], storage=:dense,
    integrator=(; method=:adaptive, abstol=1e-11, reltol=1e-9,
                maxsteps=100_000, maxstates=4096))

gates = [gate(value) for value in amplitudes]
```

Use a weak, noncommuting fixture for this smoke test. Strong drift may
require an interaction frame or smaller steps. Compile `Ω` alone to
inspect the matrix before exponentiation. Use `dyson(U; order=2)` for
the series itself. The same options must work for scalar integrals
multiplying operators that were written by hand.

### Contracts shared by all phases

- Keep bound variables local, even when two dummies have the same name
  or a free parameter has that name. Use signed real limits, preserve
  explicit conditions and distinguish a zero generator from an identity gate.
- Use $G_H=-iH/\hbar$. QD supplies the waveform, support, discontinuities,
  local or absolute phase convention, and units. Convert cycles per unit
  time to angular frequency exactly once. Never round pulse lengths to
  carrier periods, freeze an envelope implicitly or insert an RWA.
- Use the existing QExpr endpoints and algebra. Keep formal maps out of
  construction, simplification and evaluation. Preserve factor order and
  supplied whole-word projections. A projected product can differ from
  the product of projected operators.
- SQT owns symbolic time ordering, scalar evaluation and matrix assembly.
  QD owns device calibration, fitting and experimental comparisons. Keep
  benchmarks runnable without QD. Defer open systems and leakage models.
- Keep `max_terms` for symbolic work and `max_dims` for matrix size.
  Count intermediate work before allocating it. Budget scalar states,
  solver steps and gate subdivisions separately. Report the exhausted
  limit and operation. Never substitute a lower order after failure.

## Code boundaries

| Location | Responsibility |
|---|---|
| [Algorithms](../../src/quantum/algorithms/) | Add `integration/` for scalar recurrences and dependency ordering, `expansions/` for series recurrences and `floquet/` for harmonic recurrences. They take algebra operations as arguments. |
| [Canonical transformations](../../src/quantum/formalisms/canonical/transformations/) | Adapt binders, factor scalar integrands, simplify words, apply frame and harmonic rules, return ordinary QExprs or named results. |
| [Canonical compilation](../../src/quantum/formalisms/canonical/compilation/) | Add `integrals.jl` to build scalar plans. Connect parameter selection, evaluation, affine assembly, storage and existing matrix backends. |
| [Extensions](../../ext/) | Provide an optional adaptive scalar solver. Keep QuantumToolbox wrapping independent of the choice of solver. |
| [Procedures](../../src/quantum/procedures/) | Persist validated declarations and symbolic inputs. Recreate local evaluators on load. |

Keep existing public entry points and include order working throughout.
Move [time ordering](../../src/quantum/algorithms/time_ordering.jl) only
when another series needs its machinery. No new expression language or
general-purpose solver framework is required.

## Phase A — Finite gates

### A1. Recover a scalar problem

1. Add the [two-moment oracle](held_dynamics.md#first-example-and-acceptance-test)
   and the two-axis polynomial example as independent checks. Pin the
   held forms, sign, adjoint, reversed interval and endpoints. Include a
   cosine with nonzero phase and a Gaussian that remains unevaluated.
2. Reuse `factor_integrals` inside the opt-in compiler path. Retain
   `evaluate_integrals` as an explicit exact pass. Pull out independent
   multipliers from each scope, including an outer time inside an inner
   integral. Extract multiplicative parameters even when Symbolics
   represents the entire scalar product as one leaf. Never move a factor
   past its own binder. Check conditions before cancelling a coefficient.
3. Normalize scalar sums into bounded linear combinations of ordered
   integrals. Preserve symbolic coefficients and combine identical fixed
   operator words. Respect active domain guards. Reject a remaining
   operator depending on integration time, a held sum, product or
   propagator, or a genuinely coupled kernel such as $\exp(t_1t_2)$ with
   an error identifying that subexpression.
4. Build an immutable dependency graph. Identify dummy variables by
   binding depth and external variables by symbolic identity. Intern each
   scalar function, its parameter dependencies and distinct inner word
   per interval. Preserve multiple uses with different weights. Use the
   original free-parameter schema before introducing internal slots.
   Neither generated slot names nor dummy times may reach `plan.keys`.

**Exit check.** Inspect the graph for $\int_a^b f(t)\int_a^t g(s)\,ds\,dt$ and
$\int_a^b h(t)\int_a^t g(s)\,ds\,dt$. It has three nonempty states, shared across
operators. Renaming $s$ changes nothing. Changing a lower limit must
prevent incorrect sharing. Swapping $f$ and $g$ generally changes the result.

### A2. Evaluate the graph

For each oriented interval integrate all required inner words together.

$$
J_\emptyset=1,\qquad
J_{fw}(a)=0,\qquad
\frac{dJ_{fw}}{dt}=f(t)J_w(t).
$$

An ordered word here lists scalar kernels from latest to earliest
integration variable. Implement a vector right-hand side that samples
each distinct kernel once per call. It must never construct a QExpr or
a Hilbert-space matrix. The first implementation splits complex
coefficients into real kernels and complex weights and uses Float64
states, finite real bounds, common lower limits and immediate-parent
upper limits. Independent
definite integrals can be computed first as constants. Reject unsupported
moving limits without guessing a quadrature rule.

Use a solver-independent graph evaluator with an optional Julia extension
for an adaptive nonstiff ODE method. Start by checking a minimal
SciMLBase and OrdinaryDiffEqTsit5 environment against the supported Julia
versions. Pin tested compatibility ranges before adding weak dependencies.
Keep exact workflows usable without the extension. Give a precise import
hint when numerical integration is requested without a solver.

Validate tolerances, finite samples, direction and termination status.
Skip zero-width intervals after checking conditions. Accept declared
breakpoints in physical time, advance through them in traversal order and
carry the full scalar state across each one. Splitting the scalar solve
does not restart a Magnus series. Test narrow pulses, oscillatory kernels
and tolerance refinement against independent quadrature. Surface failures
with the interval and kernel or solver status.

### A3. Assemble a reusable gate

- Leave `integrator=nothing` as the existing strict compilation path.
  With integration enabled, validate bounds and conditions, lower supported
  held integrals before ordinary operand expansion, and pass private
  scalar slots into the existing coefficient evaluator. Complex results
  stay internal. The normal real input and dictionary contracts remain.
- Classify a result by the union of kernel, limit, breakpoint and inner
  dependencies. Precompute fixed terminal values once. A fixed inner
  function needed along a dynamic trajectory still needs its time history.
  Include it in that solve. Never replace it by its endpoint value.
- Solve each runtime group once per evaluation. Share results across
  matrix terms and exponential operands. Maintain call-local workspaces
  and immutable precomputed results. No global memoization. Test changing
  width, phase, frequency and duration separately and in concurrent calls.
  Reserve `plan(p,t)` for existing external time evaluation. A dummy
  integration variable never consumes that argument.
- Preserve `evaluate!`, `scalar`, `energy_shift` and existing output
  types. Test sparse generators, dense gates, composite QuantumToolbox
  dimensions and complete product bindings. Keep the dense matrix
  exponential restriction. Leave `herm_check` off for anti-Hermitian
  generators. Do not silently symmetrize a truncated series.
- Export `compiled_terms` normally after all integrals become fixed.
  For live integral groups, initially reject independent callbacks with
  guidance to call the whole plan. A callback per matrix would duplicate
  the solve. Instrument tests for state count, solves and kernel calls.

**First usable release.** Run the target workflow on a two-level fixture
and the same drive on a larger oscillator. Hold the scalar words fixed
and verify identical scalar workload. For well-scaled fixtures require
absolute coefficient error below $10^{-9}$ with tightened tolerances.
Verify zero solves per new amplitude and one solve per distinct dynamic
interval group. Compare the gate with an independently assembled
second-order result before measuring truncation error against direct evolution.

### A4. Interaction picture and higher orders

Use the existing `frame_transform` convention $\phi=W^\dagger\psi$.
For a static reference $D$, take $W(t)=\exp[-iD(t-r)/\hbar]$ with
explicit origin $r$. Integrate $W^\dagger(H-D)W$ and restore
$U(b,a)=W(b)U_I(b,a)W^\dagger(a)$. Reuse known commutator gaps to attach
the phase $e^{i\Delta(t-r)/\hbar}$ to each transition. Apply this to the
fixed operator before multiplying by its arbitrary envelope. The current
`rotating_frame` expects finite harmonics for the whole Hamiltonian.
Do not feed it an unsupported Gaussian or discard unresolved terms.
For unknown gaps require an explicit transformed model or use the original
frame. Check $H=D$, a detuned qubit and two equivalent frame origins.

Test independent I and Q drives through fourth order. Keep the existing
ordered Magnus formulas as a small-order reference. Where permutation
growth dominates, implement a graded recurrence for $U'=G_H U$,

$$
\dot\Omega_n=\sum_{k=0}^{n-1}\frac{B_k}{k!}
\sum_{j_1+\cdots+j_k=n-1}
\operatorname{ad}_{\Omega_{j_1}}\cdots
\operatorname{ad}_{\Omega_{j_k}}G_H .
$$

Use positive $j_i$, $B_1=-1/2$ and the empty term only at $n=1$.
Collect and prune brackets before forming integrals. Products of inner
integrals can be evaluated as products of already shared scalar states
at the current time. Extend A1's graph for those products before enabling
this path. Cross-check degree by degree against the formal Dyson logarithm
and the existing formulas. Preserve the current order-three BCH limit
for products of held propagators. For explicit interval steps multiply
the individual gates with later intervals on the left.

### A5. Recipes and the QD benchmark

Register `propagator`, `dyson`, `magnus`, `factor_integrals` and
`evaluate_integrals` in the procedure loader for operator-valued steps.
Keep the QExpr return contract. Store the declaration and bind the same
external `t` used by the input Hamiltonian. Recreate fresh locals on every
replay. Test name capture, free endpoints, parameter history and numerical
agreement after a YAML round trip. The current reader checks the exact
ordered external names. Accept legacy declarations of newly trusted
operations only through an explicit compatibility check against the old
binding list. Do not ignore unrelated extra names or load callable code.
Never persist compiled closures, matrices or solver state.

Add one short runnable example for the two moments and one for I/Q
interaction-picture evolution. Run the comparison protocol below before
moving to periodic approximations. A failed accuracy target is useful
data. Keep unconverged gates out of the recommended workflows.

The [analytic reference tests](../../test/quantum/canonical/pulse_convergence.jl)
use a rotating two-level drive with a known lab-frame solution. At fixed
order two, splitting one interval into four lowers the Frobenius error
from about 0.089 to 0.00046. For a stronger pulse even order four gives
an error of about 0.5 while retaining unitarity. Check phase-sensitive
errors against independent evolution before relying on an order.

The transmon benchmark brought the fixed partition check forward from
C3. On the two detuned validation pulses the worst order-four error
against the two-state solve fell from 0.00259 to 0.000034 for two steps
and 0.00000782 for four steps. The [benchmark results](../../docs/examples/transmon-x-gate.md#what-dominated-the-gate-error)
separate the single-interval batch timing from the partition checks.
The two-state projection missed the charge-reference target even with
direct evolution. Recheck a larger model before recommending a workflow
for a device fit.

## Phase B — Periodic drives and effective models

### B1. Integrate polynomial harmonics exactly

Extend `evaluate_integrals` using the signed convention in
[harmonics.jl](../../src/quantum/formalisms/canonical/transformations/harmonics.jl).
Represent each term by a polynomial degree, frequency and coefficient.
Multiply by convolving frequencies and adding degrees. For
$I_p=\int_a^b t^p e^{-i\nu t}dt$ use the polynomial rule at zero.
Otherwise integrate by parts only with a proven nonzero frequency.

$$
I_p=\frac{[t^p e^{-i\nu t}]_a^b-p I_{p-1}}{-i\nu}.
$$

Omit the second term for $p=0$. Keep unresolved cases held for later
substitution or A2. Recheck the frequency after every convolution.
Preserve endpoint phases and avoid floating comparisons to identify
integer harmonics. Test cancellation, the zero-frequency limit,
symbolic phase, nonzero start, reverse direction and nested upper limits.
Compare with the scalar solver near resonance to detect cancellation
in numerical evaluation. Route ill-conditioned numerical cases to the
original integral when explicitly enabled or report loss of precision.

### B2. Floquet–Magnus and micromotion

Use [`floquet_magnus(H; time=t, period=T, origin=r, order=n, hbar=1)`](../../docs/guide/floquet.md).
Require positive period and established integer multiples of the declared
fundamental. Orders one through four are supported.
Use the same generator over $[r,r+T]$ and set
$H_F=i\hbar\,\Omega(r+T,r)/T$. Record the origin and degree in the
result. One Magnus term gives the average. Keep this degree distinct
from the inverse-frequency order used below.

Expose `F.hamiltonian`, `F.micromotion(t)` and `propagator(F, (a,b))`.
In the stroboscopic convention use $P(r)=I$. Build the periodic part
from the partial interval at phase $s=(t-r)\bmod T$,

$$
P(t)=U(r+s,r)e^{iH_F s/\hbar},\qquad
U(b,a)=P(b)e^{-iH_F(b-a)/\hbar}P^\dagger(a).
$$

Use the same truncated generator for the partial and complete intervals.
Evaluate phase reduction numerically for bound times and keep symbolic
remainders explicit until resolvable. Reuse a one-cycle formula with
symbolic constant I/Q amplitudes. A finite Gaussian stays on the A path.
An explicit frozen-envelope comparison may substitute a new amplitude
per interval, preserving the carrier clock and both endpoint corrections
at every change. It must include any short final interval.

Check $P(r)=P(r+T)=I$, a commuting drive, a circularly driven qubit,
phase changes, several periods plus a remainder and an interval crossing
the origin. Compare the physical gate to direct evolution at intermediate
times. Report accumulated error as the number of periods grows.

### B3. van Vleck

Use [`van_vleck(H; time=t, period=T, order=k, hbar=1)`](../../docs/guide/van-vleck.md) with the same
gate reconstruction and a different gauge. Use $P=\exp(-iK)$ with
zero-mean Hermitian kick $K$. At each power of $1/\omega$ expand
$P^\dagger H P-i\hbar P^\dagger\dot P$, retain its mean and solve
for the next kick from the oscillatory part. Include the commutators
in the exponential derivative. Compute the extra kick degree needed
by the time derivative. The [recurrence](../../src/quantum/formalisms/canonical/transformations/van_vleck_series.jl)
supports orders zero through two. The [tests](../../test/quantum/canonical/van_vleck.jl) check the transformed
Hamiltonian residual per degree and the kick mean. Compare shifted
origins, reconstructed gates and quasienergies modulo $\hbar\omega$
against B2 in its regime of validity. See
[Eckardt and Anisimovas](https://arxiv.org/abs/1502.06477) for the
phase conventions.

### B4. Driven Schrieffer–Wolff

The [gate calculation](../../src/quantum/formalisms/canonical/transformations/sw_evolution.jl)
reuses [driven SW](../../src/quantum/formalisms/canonical/transformations/driven_sw.jl)
and its existing algebraic orders one through four. It uses
`dressing(sw, t)` at each endpoint and evolves under
`sw.effective_hamiltonian`. The default split keeps exact resonances
and requires evidence before dividing by $\Delta-\hbar\nu$.
The [tests](../../test/quantum/canonical/sw_evolution.jl) check the
static limit, detuning, the connection sign and both endpoint factors
for noncommuting generators. A cosine drive checks that a retained
resonant term and a counter-rotating correction work together.
A slowly varying substitution in an SW generator requires its
envelope derivative. Keep such drives on A until the derivative terms
are accounted for. Finite resonant Floquet blocks remain a
[separate experiment](qd_dynamics.md#reference-experiments-for-the-individual-methods).

## Phase C — Alternative propagators and error control

### C1. Fer expansion

[`fer(U; order=n)`](../../src/quantum/formalisms/canonical/transformations/fer.jl)
acts on one held interval. The [recurrence](../../src/quantum/algorithms/time_ordering.jl)
truncates each bracket by Hamiltonian degree. Starting with $A_0=G_H$,
compute

$$
F_{j+1}(t)=\int_a^t A_j(s)\,ds,\qquad
A_{j+1}=\sum_{k\ge1}\frac{(-1)^k k}{(k+1)!}
\operatorname{ad}_{F_{j+1}}^k A_j.
$$

The result is $e^{F_1}e^{F_2}\cdots$ at the endpoint. The recurrence
stops when no retained degree survives. Fixed operator terms share A4's
scalar product states with Magnus. The [tests](../../test/quantum/canonical/fer.jl)
check commuting drives and re-expand all three exponentials of a
three-axis drive against independent Dyson coefficients through degree
four. See [Blanes et al., section 2.10](https://arxiv.org/abs/0810.5488).

The [notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/fer.ipynb) uses the lab-frame Hamiltonian
$g(Z+tX)$ on $[0.2,1.4]$ with $\hbar=1$. At $g=0.2$ the Frobenius
gate error fell from $1.614\times10^{-2}$ at degree one to
$1.136\times10^{-4}$ at degree four against a 2048-step RK4 reference.
It also checks $g=0.1$ and $0.3$ with the same compiled gate.

A separate fourth-degree check used a Gaussian-modulated carrier,
$H=0.2 Z+g\exp[-(t-0.75)^2/(2\sigma^2)]\cos(2\pi t+0.13)X$
with $\sigma=0.3125$ on $[0.125,1.375]$ in the same units. The compiled
QuantumToolbox plan required no further scalar solves over 100 equally
spaced amplitudes from $-0.3$ to $0.3$. The gate error at both ends
was $4.44\times10^{-5}$ against RK4. This checks reuse and accuracy.
A speed comparison still needs timings on the target system.
Versions were Julia 1.13.2, Symbolics 7.46.0, QuantumToolbox 0.52.0,
SciMLBase 3.63.5 and OrdinaryDiffEqTsit5 2.2.0.

### C2. Commutator-free propagation

[`commutator_free(U; order=4)`](../../src/quantum/formalisms/canonical/transformations/commutator_free.jl)
returns one step. This order denotes convergence in the step size.
Order two uses exponential midpoint. The default uses the two-exponential
[fourth-order scheme of Alvermann and Fehske](https://arxiv.org/abs/1102.5071).
For step width $h$ sample $G_H$ at $a+h(1/2\pm\sqrt3/6)$, calling the
earlier and later samples $G_1,G_2$ for positive $h$. With
$\alpha=(3-2\sqrt3)/12$ and $\beta=(3+2\sqrt3)/12$, return

$$
e^{h(\alpha G_1+\beta G_2)}e^{h(\beta G_1+\alpha G_2)}.
$$

The [tests](../../test/quantum/canonical/commutator_free.jl) cover
constant drift, time reversal, stored procedures and convergence.
For the [lab-frame example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/commutator_free.ipynb)
with $\hbar=1$, $\delta=0.2$, $A=0.4$ and $\omega=2.25$ on $[0.37,2.21]$,
the measured orders from 16 to 32 steps were 2.001 and 3.999.
At eight samples and eight exponentials the respective Frobenius errors
were $7.017\times10^{-3}$ and $2.97\times10^{-4}$.

Using the same Gaussian carrier, package versions and lab frame as the
C1 check, the compiled QuantumToolbox steps also reproduced RK4 for
$g=\pm0.3$. Refining from 32 to 64 steps gave orders 2.0002 and 4.0082.
At 64 steps the errors were $2.18\times10^{-6}$ and $4.26\times10^{-10}$.
The fourth-order calculation used twice as many exponentials at that grid size.

### C3. Gate subdivision and diagnostics

[`propagate(step, (a, b), args...)`](../../src/quantum/algorithms/expansions/propagation.jl)
uses an absolute grid with `steps` equal intervals plus interior
`boundaries`. The [compiled adapter](../../src/quantum/formalisms/canonical/compilation/propagation.jl)
uses the first two free parameters for the endpoints and forwards
the remaining values unchanged. The [tests](../../test/quantum/canonical/gate_subdivision.jl)
check multiplication order, reverse traversal, failure limits, reuse
of rejected trials, the scalar solver and QuantumToolbox dimensions.

With `tol`, compare each full step with two half steps in normalized
Frobenius norm. Keep the refined result when the difference fits the
duration-weighted budget. Otherwise bisect and reuse the two samples.
`max_steps` bounds step evaluations and `min_width` limits subdivision.
The [undersampling example](../../docs/guide/commutator-free.md#When-two-estimates-agree-and-both-are-wrong)
shows why this estimate also needs an independent grid-spacing check.

On the same Gaussian carrier as C1, use $g=0.3$, four initial intervals,
boundaries at 0.4 and 0.99, and `tol=1e-6`. The errors below are
$\lVert U-U_{\mathrm{RK4}}\rVert_F/\sqrt{2}$ against 2048 RK4 steps.
The scalar solver used `abstol=1e-13` and `reltol=1e-12`.

| Step | Accepted | Rejected | Evaluations | Exponentials | Scalar solves | Solver steps | Error |
|---|---:|---:|---:|---:|---:|---:|---:|
| Commutator-free 4 | 33 | 27 | 126 | 252 | 0 | 0 | 6.94e-9 |
| Magnus 2 | 16 | 10 | 58 | 58 | 58 | 1585 | 1.24e-8 |
| Fer 2 | 30 | 24 | 114 | 228 | 114 | 2205 | 3.41e-9 |

These counts describe one pulse. Measure runtime on the target model
before choosing a method for a batch.

## Verification and release

The [measured pulse comparison](../../docs/examples/transmon-x-gate.md#which-pulse-workflow-should-i-reuse)
uses two and four charge eigenstates. On the recorded run, four-level
CF4 took 310 ms for 100 amplitudes after preparation, compared with
2,801 ms for four-level `sesolve`. Their worst RMS errors against
101 charge states were 6.47e-5 and 7.85e-6 respectively. The projected
two-level model missed the charge target even with direct integration.
Two-step fourth-order Magnus did meet the same-model target in 4.47 ms
per prepared batch. The timings apply to fixed-shape amplitude changes.
The notebook separately checks changed shapes and fractional endpoints.

- **Regression suite.** Add focused files beside
  [integral evaluation](../../test/quantum/canonical/integral_evaluation.jl),
  [compilation](../../test/quantum/canonical/compilation.jl) and
  [procedure storage](../../test/quantum/procedure_storage.jl). Register
  core tests in [runtests.jl](../../test/runtests.jl). Exercise base-only,
  scalar-solver, QuantumToolbox and combined environments. Verify the
  original exact, sparse and allocation tests when no integrator is used.
- **Physics checks.** Validate integrals against exact moments and an
  independent quadrature. Compare each expansion to its own order first.
  Then vary order, integration tolerances and gate partition separately.
  Test unitarity for Hermitian input to exponential methods and report the
  Dyson defect without renormalizing. Include a deliberate failure to
  converge, a reversed pulse pair and an independent holdout sweep.
- **End-to-end benchmark.** Extend the self-contained
  [transmon notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb). Use the
  same model and smooth pulse in QuantumToolbox `sesolve` first. Also
  compare to the 101-state charge reference to isolate model error.
  Sweep amplitude, width, phase, detuning and fractional cycle durations.
  Report phase-aligned RMS and X fidelity on the unrenormalized logical
  block. Keep phase-sensitive frame checks on the full matrices.
- **Cost.** Measure model setup through the first gate, scalar preparation,
  warm solves, assembly, exponentiation, allocations and a measured
  100-pulse batch. Compare with reused direct models and cached identical
  gates. Plot time versus both error and fidelity. Filter on accuracy
  across the sweep and rank by measured batch time. Report crossover
  points or a lack of speedup. Never hard-code machine timing as a test.
- **Handoff.** Each milestone includes tests and a short pedagogical
  example. Mark public interfaces available only after execution in
  a fresh Julia process. Run the docs build for published examples.
  Record units, frame, approximation order, dependency versions and
  validated parameter range. QD can then compare held-out sequence
  probabilities under drift using the [sequence protocol](qd_sequences.md#delivery-order-and-comparison).
