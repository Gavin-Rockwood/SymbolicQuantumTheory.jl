# Effective gate processes for a live QuantumDevices twin

The first benchmark is **the time from a change in device parameters to
updated predictions for a batch of measured gate sequences**. Include
the cost of computing derivatives for the fit. Hold out sequences at
different depths to test the model. Work within the logical subspace
and defer leakage. The following is a design proposal.

The [symbolic dynamics plan](held_dynamics.md) covers ordered products,
propagators and Dyson and Magnus expansions. The
[pulse example](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/pulse_coefficients.ipynb) obtains a
symbolic generator matrix for reuse across trial controls.
The [SQT implementation plan](time_evolution_implementation.md) extends
that example to smooth pulses and sets the gate benchmark for this application.

## Start with an experiment

Take a qubit prepared in $|0\rangle$. Model its nominal quarter turn by

$$
U_X(\epsilon)=\exp[-i(\pi/2+\epsilon)X/2].
$$

For $n$ identical pulses on the same axis with no intervening evolution,

$$
p(1\mid X_{\pi/2}^n)=\sin^2[n(\pi/2+\epsilon)/2].
$$

At $n=4k$ the leading error in this probability is quadratic in
$\epsilon$. At $n=4k+1$ the slope at zero is $n/2$. Those two families
have very different value for estimating the sign of a small drift.
Test both. Vary idle duration and analysis phase in a Ramsey sequence to
separate detuning from an angle error. Include preparation and readout
parameters separately so their offsets do not become spurious gate errors.

This is a useful target for SQT. Given a Hamiltonian, a pulse and a
chosen approximation, produce the gate **as a function of the physical
parameters**. QD can then update the prediction above without repeating
a time-domain simulation for every pulse occurrence.

## What should cross the package boundary?

1. **SQT derives and compiles the model.** Reuse the [analytic procedure](analytic_recipes.md)
   to record how circuit parameters determine the effective coefficients.
   Store the chosen frame, input and output basis, units, approximation
   order and validity conditions. Factor each gate into fixed operators
   and a small set of scalar functions. Compile an operator expression
   with an explicit tensor order and a dictionary of local matrices.
   Reuse the callable for each new parameter vector. Keep the same
   parameter order when adding sensitivities later.
2. **QD binds the actual device and controls.** Identify distinct
   scheduled gates or simultaneous layers in the sequence batch. Evaluate
   each distinct process once per parameter update. Reuse it everywhere
   that the incoming control context agrees. Build the sequence structure
   once and invalidate only entries affected by a changed parameter.
3. **QD predicts measured outcomes.** Propagate a state along shared
   prefixes. Reuse powers of repeated blocks and share measurement effects
   on common suffixes when differentiating. Compare probabilities with
   measured counts using a binomial or multinomial likelihood. Update a
   small set of identifiable physical parameters and test predictions
   on sequences excluded from the fit.

### From a symbolic model to a callable matrix

Use the [standalone compiler](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/compile_operators.ipynb)
for the part of QD's model builder that turns a symbolic expression
into a numerical matrix. QD supplies the physical basis, truncations
and parameter values. SQT embeds the supplied operators in tensor
order and compiles the scalar dependence. The first space varies
slowest, as in `operator_matrix`. Keep unit conversions explicit.

Use `parameters` for captured values and `free_parameters` for the
ordered controls. In a standalone calculation SQT can infer the free
inputs from omissions or `missing`. QD should pass its chosen controls
explicitly so a missing device value fails at compilation. Keep recipe
precedence and the operating point for physical basis construction in QD.

For a sum of fixed matrices with scalar coefficients, obtain
`compiled_terms(plan)` and wrap the constant matrix and each driven
matrix in the desired simulator representation. Each residual
coefficient accepts a parameter dictionary and a time. Fold a fixed
factor into its matrix only when it multiplies the residual. In
$3g\sin(2a)X$ with $g=2$, store $6X$ and evaluate $\sin(2a)$.
Keep $2$ inside the sine.

For QD parity, apply the global scale to the energy-shifted operator
and set the desired Hermiticity tolerance explicitly. SQT leaves
Hermiticity cleanup off by default since a general operator can be
non-Hermitian. Keep the projection step separate from this cleanup.

The distinction between a local operator and a local product matters
at a cutoff. For a projection $P$, the product $PABP$ can include a
path through a discarded state. Multiplying the two projected matrices
gives $PAPBP$ and loses the contribution $PA(I-P)BP$. When QD has
already computed the full projected product, pass it under the key
`A * B`. Retain the order within each system when separating
independent factors.

The QD migration is separate. Before removing its existing compiler,
compare static and parameterized matrices on the same basis, including
the cutoff case above. Keep pulse scheduling, device-specific scaling,
tracking, basis projection and QuantumToolbox objects in QD.

QD currently exposes phase-preserving propagators and projections in
`src/gates/evolution/retrieval.jl`. Preserve its convention for
relative phases. A virtual Z update changes the reference of subsequent
drives. An idle contributes physical evolution. Count each exactly once.
An always-on interaction across two parallel gates requires a joint layer
unless its factorization has been established. Represent absolute carrier
phase, control history and simultaneous drives explicitly where they
change the result. A gate name by itself is an insufficient cache key.

## One process, several useful representations

Start with coherent evolution. A one- or two-qubit unitary has dimension
2 or 4. Use it directly when calculating pure-state trajectories.
Provide an explicit process matrix on request. In the ordered, unnormalized
Pauli basis $P_i$, with $d=2^q$ and $\mathrm{Tr}(P_iP_j)=d\delta_{ij}$,

$$
R_{ij}=\frac{1}{d}\mathrm{Tr}[P_i\,\mathcal E(P_j)],
\qquad r_i=\mathrm{Tr}(P_i\rho),
\qquad e_i=\frac{\mathrm{Tr}(M P_i)}{d}.
$$

For the chronological sequence $g_1,\ldots,g_L$ and measurement effect $M$,

$$
p(M\mid s,\theta)=e^\mathsf{T}R_{g_L}(\theta)\cdots R_{g_1}(\theta)r.
$$

This Pauli transfer matrix (PTM) has dimension 4 or 16 for one or two
qubits. If the desired process is the Pauli $\chi$ matrix, the coherent
case is particularly cheap. Write $c_i=\mathrm{Tr}(P_iU)/d$. Then
$\chi=cc^\dagger$ in the convention
$\mathcal E(\rho)=\sum_{ij}\chi_{ij}P_i\rho P_j^\dagger$.
Compose unitaries or PTMs, since ordinary multiplication of $\chi$
matrices does not compose gates. Keep operations local and avoid building
a dense $4^q$ by $4^q$ matrix for a whole processor.

For derivatives let $r_{j-1}$ be the forward state before step $j$ and
$e_j$ the effect propagated backward through the steps after it. With
fixed preparation and measurement,

$$
\partial_\theta p=\sum_{j=1}^L e_j^\mathsf{T}
(\partial_\theta R_{g_j})r_{j-1}.
$$

Include endpoint derivatives when fitting preparation or readout.
Use the sensitivity matrix across sequences to find parameter combinations
the data cannot distinguish. Keep a physical reference frame fixed.
See [Nielsen et al. on gate set tomography](https://arxiv.org/abs/2009.07301)
and [Wittler et al. on learning physical device parameters](https://arxiv.org/abs/2009.09866).

## Which analytical approximation should produce the gate?

**First choice for small drifts.** Solve a reference gate $U_0(t)$ once
and use interaction-frame Magnus for the residual. Write all frequencies
in cycles/ns. For $F(t)=F_0(t)+\sum_a\delta\theta_a F_a(t)$, prepare

$$
G_a=2\pi\int_0^T U_0^\dagger(t) F_a(t) U_0(t)\,dt,
\qquad
U(T;\theta)\simeq U_0(T)\exp[-i\sum_a\delta\theta_a G_a].
$$

This gives the exact first derivative at the reference for a fixed
duration and basis. Include endpoint terms for changes in duration or
basis. The approximation stays unitary at every evaluation. Add selected
second-order commutators and nonlinear control derivatives only where
held-out sequences justify the additional cost. If drift exceeds the
validated region, refresh the reference. Compose the resulting small
gates without re-expanding the entire sequence in the drift.

**Closed blocks.** An isolated exchange pair with a constant traceless
frequency matrix $B=\delta Z/2+\mathrm{Re}(J)X-\mathrm{Im}(J)Y$ obeys

$$
U(\tau)=\cos(2\pi b\tau)I-i\frac{\sin(2\pi b\tau)}{b}B,
\qquad b=\sqrt{\delta^2/4+|J|^2}.
$$

Use the continuous limit at $b=0$. Restore the common phase of the pair
relative to $|00\rangle$ and $|11\rangle$. Track their phases too. Test
repeated exchange cycles and prepare the second qubit in both logical
states for conditional Ramsey. These probe exchange and residual $ZZ$
even when a single population-transfer experiment looks accurate.

## What to borrow from Alexandre Blais and collaborators

The following papers address different costs in the twin. The first two
provide especially useful tests for the approximation above.

### Reuse the fast carrier dynamics

[Shillito, Gross, Di Paolo, Genois and Blais, *Dysolve*, Sec. III](https://arxiv.org/pdf/2012.09282)
separate the time-ordered integrals of oscillating drives from the pulse
amplitudes. For fixed drift Hamiltonian, drive operators, carrier frequencies,
step width and truncation order, prepare a collection of Dyson operators.
Each time slice then combines them with products of envelope samples and
carrier phases. Derivatives of those products are inexpensive.

Try this for QD's microwave quarter turn when the envelope varies too
much for a local correction. Compare against Magnus and direct evolution.
Changing a carrier frequency or the drift Hamiltonian generally invalidates
the prepared operators. Their number grows rapidly with order and tones.
A truncated Dyson sum can lose unitarity, so check long repeated sequences
before adopting it. Keep the numerical contractions in QD.

### Include the drive when deriving the coupler parameters

[Petrescu et al., Eqs. 42–43 and Appendix E](https://arxiv.org/pdf/2107.02343)
include the drive-dependent static quadratic terms before diagonalizing
the coupled oscillators. The resulting frequencies and mode participation
depend on the modulation amplitude. Part of the Stark shift is already
present at this step.

For the [three-transmon procedure](../../demos/two_qubit_one_coupler_v2.ipynb),
offer a normal-mode substitution with paired phase and charge coefficient
matrices preserving the canonical commutators. Retain their dependence
on bias and modulation in the history. Transform the nonlinear terms
and controls with the same substitution before applying driven SW.
Compare the resulting **gate phase versus modulation amplitude** with the
bare-mode derivation. Do not add a Stark term twice. This route applies
to a parametrically driven variant of the circuit. The existing baseband
exchange pulse can use the closed block and ramp corrections directly.

### Preserve the phase through a shaped microwave pulse

[Di Paolo et al., Eqs. 14–16](https://arxiv.org/pdf/2204.08098) separate
the carrier phase from slowly varying amplitude and frequency. For a chirp,
use $\phi(t)=\phi(0)+2\pi\int_0^t f(s)\,ds$. Tabulate tracked quasienergies
and modes along the control path, integrate the dynamical phases and
restore the endpoint modes. Account for the basis connection as needed.
Check this approximation against full evolution near small gaps or fast
ramps. [Gandon et al.](https://arxiv.org/abs/2108.11260) give a second
test case for extracting gate rates with commensurate drive tones.

### Learn what the physical model misses

[Genois et al.](https://arxiv.org/abs/2106.13126) used physics-informed
models with experimental transmon data. Their [follow-up on optimal
control](https://arxiv.org/abs/2410.22603) tested the control workflow
in simulation. For QD, first fit physically meaningful drift parameters.
Only add a learned residual if reproducible sequence-dependent errors
remain on held-out data. Check calibration drift, simultaneous gates
and pulse history before assigning an independent error to every gate.

## Delivery order and comparison

| Stage | What to build | How to judge it |
|---|---|---|
| 1 | Quarter turns, idles, virtual Z, analytic angle and detuning responses, unitary to PTM and $\chi$ | Compare probabilities and gradients on both repetition families and Ramsey sequences |
| 2 | Reusable first-order gate generators, sequence reuse and a parameter fit | Recover injected drift from simulated counts, then predict unseen depths and phases |
| 3 | Two-qubit exchange, conditional phase, correlated controls | Compare repeated exchange and conditional Ramsey against full logical evolution |
| 4 | More accurate approximations for the gates dominating prediction error | Compare second-order Magnus, reusable Dyson steps and resonant Floquet reductions on their applicable pulses |

Benchmark against both full pulse evolution and **cached numerical gates
per distinct control context**. The latter already avoids repeated
simulation within a batch. The analytical approach must also save work
across parameter updates. Report preparation time, memory, median and
tail update latency, derivative cost, reference refreshes, and held-out
probability errors versus sequence depth and shot uncertainty. Time the
entire update, including the fit. Agree on a latency target using the
actual acquisition cadence.

Start with coherent gates. The PTM interface can later include relaxation
and dephasing if the measured sequence contrasts require them. For
quasi-static fluctuations, average predictions over complete sequences
with one shared parameter draw per realization. Averaging each gate
independently assumes a different noise correlation time.

No measured latency or accuracy is available yet. The [broader dynamics
review](qd_dynamics.md) describes the underlying approximations.
