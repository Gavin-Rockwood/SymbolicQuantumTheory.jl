# Analytical dynamics for QuantumDevices

Literature and design review, 24 December 2026. The tools below are
proposals. The reference checkout is QuantumDevices.jl (QD) at
`1267ee9`. No migration or new package dependency is required for the
first comparisons.

**Current priority.** The [time-evolution implementation plan](time_evolution_implementation.md)
sets the SQT delivery order. [Effective gate processes for live sequence prediction](qd_sequences.md)
describes the QD application and reviews work by Alexandre Blais and collaborators.
The broader experiments below remain background. Defer leakage modeling
and the associated validation until after the logical sequence prototype.

## What would save work?

**Derive a small Hamiltonian once, evaluate its coefficients many times,
then check the best candidates in the original circuit.** Try this first
on the two flux amplitudes in QD's tunable coupler tutorial. Use the
same machinery for the position and width of a driven avoided crossing.
These experiments exercise different approximations.

| QD calculation | What SQT could supply | What QD should check |
|---|---|---|
| Finite exchange pulse with staggered flux ramps | A reduced time-dependent block, ramp corrections and a good starting pair of flux amplitudes | Transfer, phases and leakage over the full pulse |
| Periodic modulation of a coupler | A resonant Floquet block with Stark shifts and competing sidebands | A narrow frequency sweep around the proposed crossing |
| Microwave quarter turn | A drive-frequency correction and a pulse with suppressed leakage to the second excited level | The final gate with its actual envelope and bandwidth |
| Device design across many bias points | Exchange, conditional phase rate, sensitivities and collision locations in physical parameters | Selected operating points and regions where a reduced model loses accuracy |

QD's `src/utils/floquet/basis.jl` evolves an identity matrix through
one period and factors the propagator. `floquet_sweep` repeats this at
each point. `find_resonance` tracks modes and fits a circular quasienergy
gap. These are valuable reference calculations. For a candidate screen
we often need just two or three branches. The potential saving comes
from avoiding most full propagations and evaluating small blocks instead.

SQT already has [frames](../../docs/guide/frames.md),
[finite harmonics](../../src/quantum/formalisms/canonical/transformations/harmonics.jl),
[driven SW](../../src/quantum/formalisms/canonical/transformations/driven_sw.jl)
and [Schrieffer–Wolff through fourth order](../../src/quantum/formalisms/canonical/transformations/schrieffer_wolff.jl).
The driven algebraic solver uses exact transition gaps or conserved
charges. The finite basis solver accepts explicit blocks for static
problems. The missing combination is an explicit, nearly resonant block
with drive harmonics, together with a way to evaluate its coefficients
cheaply as controls change.

## 1. Start with the existing exchange pulse

In QD's `demo/tunable_coupler.jl`, qubit 1 ramps up first, the coupler
ramps up next, both sit at constant flux and the ramps reverse in order.
With ramp time $r$ and total duration $T$, the common plateau lasts
$T-4r$, about 20.64 ns of the 28.14 ns example. The
`docs/examples/tutorials/tunable_coupler_control.jl` optimization varies
both amplitudes at fixed timing. This is a finite pulse. Periodically
repeating it would introduce a new physical assumption.

### First estimate

Start from the [three-mode oscillator stage of the v2 notebook](../../demos/two_qubit_one_coupler_v2.ipynb)
before freezing the coupler. Preserve its [parameter history](analytic_recipes.md).
In cycles/ns write $F=H/h$, with $h$ Planck's constant. In the
ordered basis $|100\rangle,|010\rangle$ (qubit 1, qubit 2, coupler),
remove the common frequency temporarily and write

$$
F_{\rm ex} =
\begin{pmatrix}
  \delta/2 & J \\
  J^* & -\delta/2
\end{pmatrix},
\qquad
P_{100\to010}(\tau) =
\frac{4|J|^2}{\delta^2+4|J|^2}
\sin^2\!\left(\pi\tau\sqrt{\delta^2+4|J|^2}\right).
$$

This is exact for that constant block. The first full transfer on resonance
occurs at $\tau=1/(4|J|)$. Ignoring the ramps gives a starting target of
about **12.1 MHz** for $|J|$ in this example. Solve for both plateau fluxes
using $\delta=0$ and this exchange rate. Keep multiple physical solutions
when they exist. The ramps can contribute exchange and phase, so this
estimate alone cannot set the calibrated amplitudes.

### Turn the estimate into a pulse calculation

1. Retain the intended exchange pair even at zero detuning. Eliminate
   detuned states after including their virtual paths. Promote $|001\rangle$
   into the active block if the coupler approaches resonance. Track
   $|000\rangle$ and $|110\rangle$ and the relevant two-excitation leakage
   channels, including $|200\rangle$, $|020\rangle$ and coupler excitations.
   A two-state transfer probability cannot measure conditional phase.
2. Keep a fixed basis or supply the basis change $|\phi\rangle=U|\psi\rangle$.
   In the moving basis use
   $F'=UFU^\dagger-iU\partial_t U^\dagger/(2\pi)$.
   Differentiate the actual controls, including their delays. A sequence
   of independently diagonalized static blocks misses the connection
   and can introduce arbitrary phase jumps. See
   [Theis and Wilhelm](https://arxiv.org/abs/1611.02490) and the
   [adiabatic pulse study by Chen et al.](https://arxiv.org/abs/2604.05048).
3. Compose the ramp propagators with the constant plateau exponential.
   Recompute amplitude-dependent quantities for each trial. If only the
   plateau duration varies and the ramps are unchanged in their local
   frame, reuse both ramps. Restore frame endpoints and relative phases
   before projecting onto QD's idle dressed states.
4. Begin with small numerical ramp blocks as a reference. To reduce
   the work further, solve the intended evolution $U_0$ and expand the
   remaining error in its interaction frame. For
   $A(t)=-i2\pi U_0^\dagger(t)[F(t)-F_0(t)]U_0(t)$ use

$$
\Omega_1=\int_0^T A(t)\,dt,\qquad
\Omega_2=\tfrac12\int_0^T dt_1\int_0^{t_1}dt_2\,
[A(t_1),A(t_2)].
$$

The approximation is $U_0(T)\exp(\Omega_1+\Omega_2)$. Factor scalar
pulse integrals from operator commutators. Precompute integrals only
when their entire parameter dependence permits it. For general envelopes,
small scalar quadratures are useful too. Preserve leakage paths in the
commutators before projection. A Hermitian model confined to the logical
space alone predicts zero leakage by construction.

The [Magnus control method of Ribeiro et al.](https://arxiv.org/abs/1610.01105)
gives the underlying perturbative construction. Two especially relevant
2026 preprints study [single-channel flux corrections on a tunable-coupler
iSWAP](https://arxiv.org/abs/2609.20766) and [optimizing the projected
error generator with a few pulse parameters](https://arxiv.org/abs/2607.28922).
The latter suggests fitting a few realizable corrections to the residual
logical and leakage amplitudes. Test this after the forward model works.

## 2. Periodic drives and resonant Floquet blocks

For qubits joined by a periodically driven coupler,
[Petrescu et al.](https://arxiv.org/abs/2107.02343) combine time-dependent
SW and numerical Floquet analysis to extract gate rates and unwanted
interactions. [Heya et al.](https://arxiv.org/abs/2302.12816) use
perturbative connectivity to limit collision searches.
[Ma et al.](https://arxiv.org/abs/2511.05031) apply sideband analysis to
both qubit and coupler modulation. Combine these ideas into a calculation
that returns the wanted interaction and its strongest competitors.

### What the calculation should return

Use SQT's negative exponential convention and QD's cycle frequencies.
For $F(t)=\sum_m F_m e^{-i2\pi m f_d t}$ require $F_{-m}=F_m^\dagger$.
Label the Fourier copies of state $a$ by
$|a,k\rangle=|a\rangle e^{+i2\pi k f_d t}$. Then

$$
K_{ak,b\ell} =
\langle a|F_{\ell-k}|b\rangle
+ k f_d\,\delta_{ab}\delta_{k\ell}.
$$

The Fourier index is bookkeeping for a periodic drive. It need not
create a physical oscillator algebra. Internally SQT's angular harmonic
key is $2\pi m f_d$. Convert units in one place.

For $\nu_{100}>\nu_{010}$ keep $|100,0\rangle$ and $|010,1\rangle$
together over the requested scan. To second order, for diagonal
unperturbed frequencies $\epsilon_i$ including the Fourier shift and
perturbation $V$, form the Hermitian block

$$
(K_{\rm eff})_{ij}=\epsilon_i\delta_{ij}+V_{ij}+
\tfrac12\sum_{q\notin P}V_{iq}V_{qj}
\left(\frac{1}{\epsilon_i-\epsilon_q}+
      \frac{1}{\epsilon_j-\epsilon_q}\right),\quad i,j\in P .
$$

The direct off-diagonal entry uses $\langle100|F_1|010\rangle$.
If only the bare coupler frequency is modulated this can vanish.
The first nonzero process may require a static dressing step or a higher
order path through the coupler. State whether the starting energies and
matrix elements are bare or dressed and count each contribution once.
For a first experiment, diagonalize or dress the static circuit once,
then expand in the drive. Check the result against direct simultaneous
expansion where both are valid.

With diagonal corrections $\Sigma_i$ and off-diagonal $J_{\rm eff}$,

$$
\delta_{\rm eff}=\nu_{100}-\nu_{010}-f_d+\Sigma_1-\Sigma_2,\qquad
G=\sqrt{\delta_{\rm eff}^2+4|J_{\rm eff}|^2}.
$$

Use the zero of $\delta_{\rm eff}$ to predict a search window. At this
zero $G=2|J_{\rm eff}|$. A frequency-dependent coupling can move the
minimum gap away from this point. Compare the predicted *minimum* with
QD's fit. For a conditional shift, use consistent unwrapped branches
for $11,10,01,00$ with the coupler in its reference state. In an exchange
doublet the sum of its two frequencies is the block trace. Individual
mode labels can be ambiguous at a crossing.

### Keep the calculation small

- Begin with explicit target states. Follow nonzero matrix elements
  and their harmonic shifts to the requested order. Include every
  intermediate on contributing paths, including counter-rotating paths.
  A sparse list of states and harmonics is enough for this step.
- Report each external channel's state, harmonic, detuning, coupling
  and perturbative order. Where possible show the interfering paths.
  Flag small denominators using coupling relative to detuning across
  the scan. Keep symbolic nonzero assumptions visible. A nonzero number
  can still be far too small for elimination.
- Enlarge the retained block around a competing resonance and recompute.
  If the block changes, track the shared subspace across the boundary.
  Dense collisions, unstable results under cutoff changes or loss of
  computational overlap should send that region back to QD. In particular,
  [Xia et al.](https://arxiv.org/abs/2506.03456) observe strong-drive
  ionization of a transmon coupler. A few-level calculation can miss
  this entirely. Check larger physical truncations too.

## 3. Which expansion should a caller choose?

| Physical question | Expansion | Quantity to check |
|---|---|---|
| What happens after a shaped pulse? | Finite-interval Magnus in an interaction frame | Size of neglected error terms and stability on subdividing the pulse |
| How does a near-resonant exchange split? | Quasi-degenerate SW on the selected Floquet states | Separation from eliminated states |
| What repeats at a chosen drive phase? | Floquet–Magnus over one period starting at $t_0$ | Dependence on start phase and convergence in the chosen frame |
| What is the slow evolution under fast periodic modulation? | van Vleck expansion plus periodic micromotion | Residual scales relative to drive frequency and absence of unresolved resonances |

The [Floquet–Magnus calculation](../../docs/guide/floquet.md) evaluates
the same Magnus integrals over one period $T_d$. In frequency units,
$F_{\rm strob}(t_0)=i\Omega/(2\pi T_d)$ on the chosen branch.
SQT returns the Hamiltonian $H_F=2\pi\hbar F_{\rm strob}$.
The [van Vleck model](../../docs/guide/van-vleck.md) provides
$H_{\rm eff}=2\pi\hbar F_{\rm eff}$ and $P(t)$ for the gate

$$
U(t,t_0)=P(t)e^{-i2\pi F_{\rm eff}(t-t_0)}P^\dagger(t_0)
$$

through the retained order. Include the frame change when comparing
operators, states and intermediate times. The effective matrix depends
on the frame convention. Compare physical propagators or quasienergies
modulo $f_d$. [Eckardt and Anisimovas](https://arxiv.org/abs/1502.06477)
explain the relation between these expansions. A large microwave carrier
alone does not justify averaging through the transition it drives.

Start with exact finite harmonics of a declared fundamental frequency.
Report harmonic cutoff, physical level cutoff, perturbation order and
inverse-frequency order separately. A chirp or an incommensurate pair
of tones has no assumed common period. Later, frozen-parameter Floquet
modes with a moving-basis connection can describe slow envelopes.
[Ding et al.](https://arxiv.org/abs/2511.03164) provide a useful test
case for simultaneous frequency and amplitude modulation.

## 4. Other tools worth building

These can reuse the reduced matrix elements, harmonic amplitudes and
parameter histories from the first two experiments.

| Priority | Tool | Concrete use and evidence |
|---|---|---|
| Early | Coefficient sensitivities and bias constraints | Differentiate exchange, detuning and conditional shift through the recorded physical substitutions. Search for acceptable rates at low DC and AC flux sensitivity. [Valery et al.](https://arxiv.org/abs/2104.07835) demonstrate bichromatic sweet spots. [Yang et al.](https://arxiv.org/abs/2601.19209) explore competing relaxation and dephasing objectives. A stationary frequency alone cannot predict coherence. |
| Early | Transition-resolved pulse integrals | Compute first-order leakage amplitudes from transformed charge or flux operators. Fit a small Fourier or derivative basis with fixed area and endpoint constraints. Test the microwave quarter turn against [FAST and higher-derivative DRAG](https://arxiv.org/abs/2402.17757). Simulate the delivered waveform when filtering matters. |
| Early | Path contributions to static and driven interactions | Explain why a cancellation occurs and which virtual states must survive truncation. Compare the static conditional shift across a zero with [Pettersson Fors et al.](https://arxiv.org/abs/2408.15402). Use absolute errors near cancellation. |
| Next | Nonlinear modulation coefficients | A sinusoidal flux through a SQUID can generate many harmonics. Start with Fourier or Bessel coefficients of the actual circuit term. Compare with direct quadrature before increasing the Taylor order. [Baskov et al.](https://arxiv.org/abs/2501.07784) derive normal-ordered process amplitudes under specific mode assumptions. Preserve those assumptions when applying the method to a coupler. |
| Later | Driven noise and readout | Dress the system–bath operators and resolve their sidebands against a specified noise spectrum. For dissipative elimination, [Malekakhlagh et al.](https://arxiv.org/abs/2206.12467) derive effective Hamiltonian and collapse terms for dispersive readout. This requires a separate open-system approximation and validation against master-equation evolution. |

## Reference experiments for the individual methods

**D0. A reusable coefficient calculation.** Take a reduced QExpr, an
ordered list of physical inputs and the procedure history. Produce
numeric evaluators for the distinct scalar coefficients and optional
Jacobians. Share repeated scalar expressions and store the operator
templates once. Preserve units, frame, retained states, substitutions,
omitted orders and conditions on eliminated denominators. Keep the
readable recipe as the saved artifact. Build numeric functions locally
when loading. A caller should also be able to supply static dressed
energies and matrix elements from QD to isolate the drive approximation
from the oscillator approximation.

**D1. Finite exchange pulse.** Deliver the two-amplitude example above.
Compare the constant estimate, small-block ramp evolution, then the
first two Magnus terms. Keep the simplest method that reliably selects
good candidates. Validate in QD with all four logical inputs. Compare
the complex gate after the agreed frame correction, per-input leakage
and the existing transfer objective. Preserve norm lost from the logical
block. Check transient coupler occupation even if the final leakage is low.

**D2. Resonant Floquet blocks.** Add integer harmonics, explicit retained
states, second-order corrections and a table of competing transitions.
Use the circularly driven two-level fixture in QD's
`test/utils/spectral_tools.jl` first. Its frequency is 1 cycle/ns and
its drive coefficient is 0.03 cycles/ns. The exact on-resonance gap is
0.06 cycles/ns with zero Stark shift. With a single cosine of the same
coefficient the resonant harmonic is halved. Check the counter-rotating
shift, a crossing at the zone boundary, a second-photon resonance and a
third level that must join the block. Then drive the three-mode coupler
and compare the center, gap, dressed subspace and conditional shift
with QD's `floquet_sweep`, `find_resonance` and `stark_shift`.

**D3. Periodic averaging.** The Floquet–Magnus and van Vleck tests
cover several time origins, intermediate times and commuting drives.
For device validation, add a near-resonant case that requires a frame
change. Verify limiting behavior by reducing the perturbation and
varying the drive frequency independently.

Keep reusable recurrences in [quantum/algorithms](../../src/quantum/algorithms/).
Canonical QExpr code supplies transition actions, commutators and
coefficient simplification. Keep formal maps out of these calculations.
QD owns device and pulse construction, optimization and reference
evolution. Pass explicit controls and harmonic content across the boundary.
An arbitrary numerical callback does not specify a symbolic drive model.

### How to decide whether the reduction helps

Use the same model, units, state ordering and parameter domain in both
packages. First compare with full propagation of the **same** oscillator
Hamiltonian. Then compare with QD's converged charge-basis model. This
separates reduction error from circuit approximation error.

1. Reserve validation points including a weak drive, a useful working
   point, a competing resonance and a fast ramp. Increase physical and
   Fourier cutoffs independently. Check convergence with expansion order.
2. Compare how well candidates rank, whether any dangerous collisions
   were missed and the full-model loss of the selected candidate. Use
   tolerances set by the calibration goal. Small coupling-to-gap ratios
   and order agreement are diagnostics, never certified error bounds.
3. Report derivation and compilation time, warm allocations and time
   per candidate, full solves avoided, validation cost and total time
   to reach the same target. QD already prepares its calibration problem
   once and evolves selected input columns. Benchmark against that path.
   If setup costs $C$ and per-point costs are $t_{\rm full}$ and
   $t_{\rm red}$, the reduction pays off when
   $N(t_{\rm full}-t_{\rm red})>C+N_{\rm check}t_{\rm full}$.
   Include fallback solves in $N_{\rm check}$.

These are proposed experiments. No speedup or fidelity has been measured.
