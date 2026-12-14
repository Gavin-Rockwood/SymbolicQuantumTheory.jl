# Toward the QuantumDevices dev tutorials

The target examples are [transmon–resonator control](https://github.com/Gavin-Rockwood/QuantumDevices.jl/blob/dev/docs/examples/tutorials/transmon_resonator_control.jl)
and [tunable-coupler control](https://github.com/Gavin-Rockwood/QuantumDevices.jl/blob/dev/docs/examples/tutorials/tunable_coupler_control.jl).
Their dev sources were inspected on 2026-12-08 (file blobs
`e021ae3b62fc76a28dc88cefe94d47248b1f200b` and
`f98c4417f734538d1ce9b3def757d529eaba8069`, respectively). This work changes
SymbolicQuantumTheory only; neither tutorial's numerical calibration was run.

## Tutorial-model notebook

The [effective-model notebook](../../examples/quantumdevices_effective_models.ipynb)
uses the tutorial Hamiltonians and parameters from the inspected local
QuantumDevices checkout at `58fab01`. It reconstructs the charge-basis
transmons without depending on QuantumDevices. It generates the symbolic
three-state virtual-path rule using the package's ordered power series,
then evaluates that rule over the physical intermediate states. This
keeps the derivation tractable without a dense symbolic SW solve over
the full multilevel system.

For the transmon–resonator, the notebook checks the dressed cavity pull
and transformed charge operator, then compares Stark shifts and gaps in
a retained sideband block against numerical Sambe matrices. The weak
drive agrees closely. At the tutorial amplitude, reduced-subspace weight
and cutoff sensitivity prevent a quantitative claim about its calibrated
carrier or pulse. For the tunable coupler, it freezes the idle projection
at the tutorial flux settings. Second-order elimination is useful at
reduced coupling, but agreement of the qutrit plateau exchange gap does
not establish convergence of the plateau model or its conditional shift.
An exact four-state spectral compression is also shown within each
finite snapshot, not as a prediction for a flux ramp or coherent gate.

The intended integration remains replacement of the QuantumDevices expression
backend. Components and immediate upstream recipes will supply the minimal
ambient space and construct these expressions directly. An old-expression-to-new-
expression conversion layer is not part of this plan.

## What this increment establishes

`transition_blocks` explicitly selects retained occupation/spin changes and,
optionally, harmonic frequencies. `TransitionSolver` handles diagonal energies
in a mixed bosonic/Pauli basis, including occupation-dependent spin splittings.
Retained resonant terms are never divided by their zero gap. The same SW driver
computes corrections and transformed observables; its residual concerns only the
eliminated sector. Harmonic selection extends this to resonant driven terms.

Two validation models anchor the next work:

- Resonant spin–oscillator exchange is retained while counter-rotating terms are
  eliminated, including the second-order energy shift and transformed drive.
- A three-mode harmonic exchange model eliminates changes in coupler occupation
  while retaining qubit exchange. It produces
  `J_mediated = g1*g2/2*(1/Δ1+1/Δ2)`, with `Δi=ωi-ωc`. The notebook uses
  the total coefficient `λ*J_direct + λ²*J_mediated` explicitly. Equal qubit frequencies are allowed;
  the eliminated coupler gaps must remain nonzero.

These are analytic reference models, not reproductions of the tutorial devices.
In particular, a Pauli spin has no f level, and the harmonic coupler proxy does
not contain the nonlinear ZZ interaction or the full capacitive counter-rotating
couplings of the tutorial.

## Transmon–resonator control

The source uses the full transmon charge Hamiltonian
`4EC*(n-ng)^2 - EJ*cos(φ)`, a resonator `νr*a†a`, and the interaction
`g*n*im*(a-a†)`. It retains ten transmon and ten resonator states after constructing
the transmon in a 121-state charge basis. Charge drives prepare g↔e and e↔f,
then couple the dressed pair f,0↔g,1. A constant periodic drive is used to locate
the Floquet resonance and Stark shift; a finite ramped pulse is calibrated later.

The next analytic target is the **effective sideband block and transformed charge
operator**, not a two-level replacement for that transmon:

1. Add a multilevel transition algebra with diagonal energies E_j and charge
   matrix elements n_jk, or an explicitly labeled Duffing approximation. Preserve
   at least g/e/f and distinguish exact component input from an approximation.
   Validate local charge matrix elements and signs against the tutorial model.
2. Retain the driven f,0↔g,1 pair. A Duffing-channel proxy has occupation change
   (−2,+1), with its resonant harmonic and adjoint. The present selector can retain
   this entire transition family; selecting only specified bosonic source levels
   requires a state-resolved block/domain extension.
3. Derive virtual-path contributions to the sideband matrix element, diagonal
   Stark shifts, and the effective charge drive. Verify the harmonic-limit
   cancellations and small-drive/coupling order scaling. Compare the resulting
   resonance center and avoided-crossing gap to a converged, small numerical
   reference before reproducing the tutorial's large Floquet scan.
4. Extend to the actual Gaussian and ramped envelopes with an explicit slow-envelope
   expansion or a differential-generator solver and boundary conditions. The
   harmonic particular solution alone does not describe turn-on/off transients.

Acceptance: a retained two-state sideband Hamiltonian with documented virtual
paths, a signed drive-induced resonance shift, and a transformed drive whose
matrix elements agree with independent weak-coupling calculations. Population
transfer, leakage, and relative phase must remain separate outputs.

## Tunable-coupler control

The source has two flux-tunable transmons and a third transmon coupler, with
`EJ(Φ)=EJmax*abs(cos(πΦ))` for symmetric junctions. All three pairwise charge-charge
couplings are retained, including a direct qubit coupling. Three levels per
component give a 27-dimensional model. Delayed, finite flux excursions tune qubit
1 and the coupler; calibration optimizes transfer, then checks the complete
computational action and leakage.

The next analytic target is a **coupler-eliminated two-qubit Hamiltonian**:

1. Replace the harmonic proxy energies and ladder matrix elements with validated
   multilevel or Duffing data, retaining the tutorial's capacitive signs and
   counter-rotating contributions. Recover the harmonic exchange formula above
   as a limiting test.
2. Retain resonant qubit exchange and any nearby leakage blocks while eliminating
   coupler-changing transitions. Derive frequency shifts, mediated exchange and
   nonlinear ZZ, increasing perturbative order only when needed for the target
   coefficient. Check the two-excitation sector, not just single-excitation transfer.
3. Treat flux-dependent H0 and operator matrix elements consistently. Current
   harmonic solvers assume time-independent H0; fixed-flux analysis can come
   first, followed by a controlled ramp/adiabatic treatment including connection
   terms. Absolute-value cusps in EJ(Φ) require an explicit local operating branch.
4. Compare effective exchange, conditional phase and leakage against converged
   reference dynamics over a range of flux values and ramp rates. An optimized
   population swap alone does not validate the effective coherent gate.

Acceptance: analytic coefficients with valid detuning/domain conditions,
quantified weak-coupling errors, and a reproducible prediction for both exchange
and computational-subspace phases before replacing expensive trajectory scans.

## Shared prerequisites and units

Both tutorials use ns and GHz energies E/h, with QuantumDevices applying 2π once
in evolution. The symbolic frame convention uses angular frequencies when
`hbar=1`. Integration must choose one explicit convention: for example, construct
an angular-frequency Hamiltonian `2π*H_GHz` and use carriers `2π*ν_GHz*t`.
Do not add that factor again downstream. Test this contract on a known rotation
and a driven two-level resonance before comparing any tutorial numbers.

Nonzero symbolic denominators are not error bounds. Multivariate level domains,
state-specific retained blocks, charge-basis/level convergence, and small-coupling
or slow-envelope estimates remain explicit validation tasks. The current retained
transition API supplies a shared foundation for both analyses, without claiming
that the full tutorial calibration workflows are already replaced.
