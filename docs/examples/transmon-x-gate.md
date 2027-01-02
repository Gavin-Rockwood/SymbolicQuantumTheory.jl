# A Gaussian X gate on a transmon

Calibrate a logical X pulse from the lowest transition of a transmon, then apply it unchanged in the charge basis, in reduced energy bases and in oscillator models. Compare the projected gates to see how the basis cutoff, static Hamiltonian and drive approximation affect the result.

Times are in nanoseconds and Hamiltonians are divided by $\hbar$, so $1\,\mathrm{GHz}$ corresponds to $2\pi$ rad/ns. These Julia excerpts come from the [original benchmark notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb), which contains the full models, solver calls, sweeps and figures. For a shorter comparison, run the [current X-gate study](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/main/examples/transmon_x_gate.ipynb).

For this example $E_C/(2\pi)=0.25$ GHz and $E_J/(2\pi)=15$ GHz in angular-frequency units. The charge calculation gives a $5.21416$ GHz transition, an anharmonicity of $-282.94$ MHz and $n_{01}\approx1.1415$. These set the carrier and the scale of the shared pulse.

## Define the reference in the charge basis

Charge states $|n\rangle$ span $n\in\mathbb Z$. Retain $n=-50,\ldots,50$ for a 101-state reference. At zero static offset charge,

$$
H_0=4E_C N^2-\frac{E_J}{2}(S+S^\dagger),\qquad
H(t)=H_0+d(t)N.
$$

Here $N|n\rangle=n|n\rangle$ and the shift $S|n\rangle=|n+1\rangle$ stops at the cutoff. Expanding the charging energy $4E_C(N-n_g(t))^2$ gives a drive $d(t)N$ with $d(t)=-8E_C n_g(t)$. The omitted scalar $4E_C n_g(t)^2 I$ supplies an overall phase. [Koch et al., *Charge-insensitive qubit design*](https://arxiv.org/abs/cond-mat/0703002).

The charge and shift operators are sparse. Bind them to symbolic operators and compile with fixed $E_C$ and $E_J$, leaving the drive as a runtime input. Setting that input to zero gives the static Hamiltonian used for calibration.

```julia
@algebra GateCharge begin
    @operator N :hermitian
    @operator S
end

function charge_model(cutoff)
    model = GateCharge(Symbol(:gate_charge_, cutoff))
    number = spdiagm(0 => Float64.(-cutoff:cutoff))
    shift = spdiagm(-1 => ones(2cutoff))
    H = 4EC * model.N^2 - (EJ / 2) * (model.S + model.S') + drive * model.N
    plan = SymbolicQuantumTheory.compile(H, model, Dict(model.N => number, model.S => shift);
                   parameters=Dict(EC => EC_rad, EJ => EJ_rad), free_parameters=(drive,), storage=:sparse)
    H0 = plan(0)
    logical = logical_charge(H0, number)
    setup = prepare_lab(logical, number; H0)
    @assert issparse(setup.drift.data) && issparse(setup.number.data)
    return (; H0, number, logical, setup)
end

charge_cutoff = 50
charge = charge_model(charge_cutoff)
```

The two lowest eigenstates define the logical basis. The notebook diagonalizes a dense copy of the static matrix once and retains sparse matrices for evolution. It subtracts the ground energy and chooses the relative phase so that $\langle0|N|1\rangle=n_{01}>0$. The eigenvalues give $\omega_{01}=E_1-E_0$ and $\alpha=E_2-2E_1+E_0$.

## Calibrate one four-sigma Gaussian

Use $d(t)=\mathcal E(t)\cos(\omega t)$ at $\omega=\omega_{01}$. Choose the whole number of carrier cycles nearest 20 ns. With $\sigma=T/4$, the pulse spans four standard deviations. Subtracting $e^{-2}$ makes the envelope vanish at both endpoints.

$$
\mathcal E(t)=A\left[e^{-(t-T/2)^2/(2\sigma^2)}-e^{-2}\right],
\qquad 0\le t\le T .
$$

The resonant two-level rotating-wave coupling is $n_{01}\mathcal E(t)X/2$. The area condition $n_{01}\int_0^T\mathcal E(t)\,dt=\pi$ fixes the normalization for an X rotation. Every model receives this same carrier and envelope, including models whose predicted transitions differ from the reference.

```julia
function gaussian_pulse(ω, n01; amplitude_scale=1.0)
    carrier_cycles = round(Int, 20ω / (2π))
    T = (2π * carrier_cycles) / ω
    σ = T / 4
    area = sqrt(2π) * σ * erf(sqrt(2)) - T * exp(-2)
    amplitude = amplitude_scale * π / (n01 * area)
    envelope = t -> 0 ≤ t ≤ T ? amplitude * (exp(-0.5 * ((t - T / 2) / σ)^2) - exp(-2)) : 0.0
    return (; pulse=(; T, ω, envelope), carrier_cycles, σ, area, amplitude)
end

(; pulse, carrier_cycles, σ, area, amplitude) = gaussian_pulse(ω01, n01)
(; T, ω, envelope) = pulse
```

## Propagate both logical states

The direct calculations use QuantumToolbox's `sesolve` with the full carrier. A `QobjEvo` pairs the fixed charge operator with a scalar callback for the drive. The reference passes sparse evolution matrices to the solver and uses the two logical eigenvectors as inputs. The notebook sets the absolute and relative solver tolerances to $10^{-11}$ and $10^{-9}$.

```julia
function lab_gate(setup, pulse; abstol=1e-11, reltol=1e-9, tstops=Float64[])
    (; T, ω, envelope) = pulse
    iszero(T) && return setup.initial' * setup.initial
    coefficient = (_, t) -> envelope(t) * cos(ω * t)
    H = QT.QobjEvo((setup.drift, (setup.number, coefficient)))
    final = similar(setup.initial)
    for j in axes(setup.initial, 2)
        ψ0 = QT.QuantumObject(setup.initial[:, j])
        solution = QT.sesolve(H, ψ0, [0.0, T]; saveat=[T], save_start=false,
                              save_everystep=false, progress_bar=Val(false),
                              abstol, reltol, tstops, d_discontinuities=tstops, maxiters=10^7)
        QT.SciMLBase.successful_retcode(solution.retcode) ||
            error("Schrödinger solver failed with $(solution.retcode)")
        final[:, j] = only(solution.states).data
    end
    return setup.initial' * final
end
```

If $V_2$ holds the two initial states, projecting the solved columns gives $M=V_2^\dagger U(T)V_2$. Each column of the resulting $2\times2$ block is the logical part of one output state. Its norm can be smaller than one when the pulse transfers amplitude to higher levels.

## Change the static model

A smaller **charge cutoff** removes charge states before the static diagonalization. A **projection onto energy levels** instead takes $k$ eigenvectors $V_k$ from the 101-state solution. It uses their actual energies and drive matrix $V_k^\dagger N V_k$. Both approaches keep the full carrier in the direct solver.

The six-level **Duffing oscillator** uses

$$
H_0=\omega_{01}a^\dagger a+\frac{\alpha}{2}a^{\dagger2}a^2,
\qquad N_{\mathrm{drive}}=n_{01}(a+a^\dagger).
$$

The leading approximation uses $\omega_{01}\simeq\sqrt{8E_CE_J}-E_C$, $\alpha\simeq-E_C$ and $n_{01}\simeq(E_J/32E_C)^{1/4}$. The matched model substitutes the two gaps and the first transition matrix element from the charge calculation. Higher charge matrix elements can still differ. For example, the Duffing coupling between levels 1 and 2 is fixed at $\sqrt{2}\,n_{01}$ in the chosen phase convention. [Koch et al., oscillator expansion and charge matrix elements](https://arxiv.org/abs/cond-mat/0703002).

The **cosine Taylor models** keep the off-diagonal static terms after expanding $-E_J\cos\varphi$ through powers 2, 4, 6, 8 and 10. They use $\varphi=i\varphi_{\mathrm{zpf}}(a-a^\dagger)$, $\varphi_{\mathrm{zpf}}=(2E_C/E_J)^{1/4}$ and $N=(a+a^\dagger)/(2\varphi_{\mathrm{zpf}})$. Each model gets its own static eigenstates and ground subtraction. At orders 4 and 8 the highest power has a negative coefficient and the polynomial is unbounded below at large phase. The finite oscillator basis matters when comparing Taylor orders. [Koch et al., oscillator approximation](https://arxiv.org/abs/cond-mat/0703002).

## Dress the drive with the Hamiltonian

Why does the matched Duffing model stop improving? Look at the first three levels. Matching the first two gaps fixes their relative energies exactly. Yet the oscillator predicts $\sqrt{2}\,n_{01}\approx1.6143$ for the charge matrix element between levels 1 and 2. The reference gives $1.5693$. A pulse resonant with the lowest transition can still visit level 2 and return with an extra phase.

A static [Schrieffer–Wolff transformation](../guide/effective.md) can correct both operators. Write $\lambda=\sqrt{2E_C/E_J}$, $\omega_p=\sqrt{8E_CE_J}$ and $n=a^\dagger a$. With the phase convention above, expanding the cosine gives, up to an additive constant,

$$
\frac{H}{\omega_p}=n-\sum_{k\ge1}
\frac{\lambda^k}{2(2k+2)!}(a-a^\dagger)^{2k+2},
\qquad
\frac{N}{n_{\rm zpf}}=a+a^\dagger,\quad
n_{\rm zpf}=\frac{1}{2\sqrt{\lambda}}.
$$

At each power of $\lambda$, choose an anti-Hermitian generator to cancel the off-diagonal terms. The commutator of $n$ with $(a^\dagger)^r a^s$ multiplies the monomial by $r-s$. This gives the divisor for every term with $r\ne s$. Terms with $r=s$ supply energy corrections.

Apply the same $U=e^S$ to both operators. Because the frame is static, the result is $UHU^\dagger+d(t)\,UNU^\dagger$. Dropping the ground energy, the first corrections are

$$
\begin{aligned}
\frac{H_{\rm eff}}{\omega_p}
&=n-\frac{\lambda}{8}\left(2n+a^{\dagger 2}a^2\right)+O(\lambda^2),\\
\frac{N_{\rm eff}}{n_{\rm zpf}}
&=\left(1-\frac{\lambda}{8}\right)(a+a^\dagger)\\
&\quad-\frac{\lambda}{8}\left(a^\dagger a^2+a^{\dagger 2}a\right)
+\frac{\lambda}{16}\left(a^3+a^{\dagger 3}\right)+O(\lambda^2).
\end{aligned}
$$

The first cubic pair changes adjacent transitions starting at $1\leftrightarrow2$. The second pair opens $0\leftrightarrow3$ and other transitions three levels apart. The notebook derives these coefficients from the cosine and oscillator commutators before selecting a basis size.

The ordinary `schrieffer_wolff(H0, V; parameter=λ)` interface takes one perturbation multiplied by $\lambda$. Here the quartic term carries one power, the sextic term carries two, and each higher cosine term has its own order. The notebook supplies that sequence to SQT's internal `sw_solve` and applies the resulting generator to the charge operator with `sw_frame`. The example uses exact rational coefficients, with one entry for each normal-ordered monomial.

After running the definition cells, derive the series once. Changing the device energies calls for another numerical evaluation of that same series.

```julia
series = sw_series(4)
sw_terms(series.charge[2])  # First correction, after the bare charge
sextic = sw_operators(series, EC_rad, EJ_rad, 6, 2, 1)
fourth_order = sw_operators(series, EC_rad, EJ_rad, 6, 4, 4)
```

Read the two SW orders separately. Retaining powers through $\lambda^h$ in the static Hamiltonian and $\lambda^q$ in the scaled charge gives ladder polynomials of degree at most $2h+2$ and $2q+1$. The pair $(2,1)$ therefore includes a sextic Hamiltonian and cubic charge. Compare $(2,0)$ with $(2,1)$ to isolate the effect of dressing the drive.

The fitted control takes $E_0,\ldots,E_3$ and the charge matrix elements $N_{01},N_{12},N_{03}$ from the reference. Choose phases with positive adjacent charge elements. The coefficient of $a^{\dagger3}a^3$ is $(E_3-3E_2+3E_1-E_0)/6$. The two cubic pairs in the charge have coefficients $N_{12}/\sqrt2-N_{01}$ and $N_{03}/\sqrt6$. This fit uses additional spectral information. The analytic expansion uses only $E_C$ and $E_J$ to determine its coefficients.

The **matched SW** comparison needs only the same three numbers as matched Duffing. It replaces the first gap, anharmonicity and $N_{01}$ of the fourth-order series with their calibrated values. It keeps all higher terms from the series, including the corrections to the drive. This separates gains from a more accurate operator from gains due to additional calibration.

For the same six levels and pulse, the analytic $(4,4)$ model has a gate RMS error of $1.23\times10^{-3}$. Even a small error in its predicted transition frequency accumulates phase during the pulse. Matching the three low-order parameters reduces the error to $1.07\times10^{-5}$, compared with $2.73\times10^{-3}$ for matched Duffing. The sextic and cubic fit uses more reference data and reaches $3.05\times10^{-6}$.

## Approximate the drive within the matched oscillator

The oscillator's rotating frame $e^{i\omega t a^\dagger a}$ gives

$$
H_{\mathrm{rot}}=(\omega_{01}-\omega)a^\dagger a+\frac{\alpha}{2}a^{\dagger 2}a^2+
\frac{n_{01}\mathcal E(t)}{2}
\left[(1+e^{-2i\omega t})a+(1+e^{2i\omega t})a^\dagger\right].
$$

Freeze the envelope at the midpoint of each fast period $\pi/\omega$. The notebook integrates the Fourier harmonics in the one-period Dyson coefficients and expands the formal logarithm through Magnus order four. First order averages out the fast pair and gives the rotating-wave generator. Higher orders include its effects through commutators. The resulting matrix polynomials can be evaluated at a new amplitude without recomputing the expansion. The oscillator’s rotating and lab frames agree at the end of the pulse because it spans whole carrier cycles. [Blanes et al., *The Magnus expansion and some of its applications*](https://arxiv.org/abs/0810.5488).

To distinguish the two approximations, the notebook also solves the matched oscillator with the full carrier and the envelope held at the same midpoints. The solver stops at the discontinuities between periods. Comparing with this solution isolates Magnus truncation. Comparing the frozen and smooth solutions shows the separate effect of holding the envelope constant. Modulated Floquet methods can account for envelope variations within a cycle. [Novičenko, Anisimovas and Juzeliūnas, *Floquet analysis of a quantum system with modulated periodic driving*](https://arxiv.org/abs/1608.08420).

## Compare accuracy and basis cutoffs

For a projected block $M$, the average squared overlap with the target X over logical inputs is

$$
F_{\mathrm{avg}}(M,X)=\frac{\|M\|_F^2+|\operatorname{tr}(X^\dagger M)|^2}{6}.
$$

Leakage reduces this fidelity. To compare two calculated gates, align their overall phase and take the RMS difference across the four matrix entries. Fidelity to X measures agreement with the target. The phase-aligned distance measures agreement between models. Errors in different approximations can partly cancel, so fidelity alone does not establish convergence. [Pedersen, Møller and Mølmer, *Fidelity of quantum operations*](https://arxiv.org/abs/quant-ph/0701138).

![Transmon gate evaluation time, infidelity to X and distance to the charge reference.](assets/transmon-gates.svg)

The charge model gives $F_{\rm avg}=0.996920251$. For a numerical check, tightening the solver tolerances by a factor of 1,000 changed its logical block by $9.4\times10^{-12}$ RMS per entry. In a separate drive-off check, the six-level Duffing solution agreed with analytic free evolution to $2.3\times10^{-10}$ RMS.

Fourth-order Floquet–Magnus comes within $1.4\times10^{-7}$ of the matched oscillator with a frozen envelope. Its distance to the smooth-envelope oscillator is $2.8\times10^{-3}$. The much smaller distance to the charge reference, $2.8\times10^{-5}$, reflects partial cancellation between the envelope and model errors for this pulse.

Keep the pulse fixed while varying the charge cutoff, projected dimension, Duffing levels or cosine order. Agreement as the charge cutoff grows tests the truncation of the charge lattice. Agreement as $k$ grows in the projected model tests how many exact energy levels participate. The Taylor curves vary the static model as well as its basis size. Raising the expansion order at a fixed cutoff need not reduce the gate error.

![Phase-aligned RMS differences from the 101-state charge reference across charge, retained-level and cosine sweeps.](assets/transmon-convergence.svg)

For this pulse, six projected eigenstates give an RMS error of $5.1\times10^{-8}$. Six matched Duffing levels give $2.7\times10^{-3}$, and adding two more leaves that error essentially unchanged. The dimension sweep distinguishes an insufficient basis from a limitation of the model.

## Time the first gate and the next pulse

**First gate.** Start from the physical parameters and the reusable algebra declarations. Construct and compile a new 101-state charge model, calibrate the pulse, prepare the chosen model, then propagate and project both logical inputs. Every model gets the same calibration. Smaller charge cutoffs require a second static solve. Energy projections reuse the calibration eigenvectors. The lab-frame Duffing method compiles a separate numerical plan. Floquet–Magnus uses the calibrated parameters and the oscillator ladder directly to construct its coefficients through the requested order.

**Next pulse.** Increase the envelope amplitude by 1% with the device, carrier and model held fixed. Each method reuses its calibration and prepared operators. Floquet–Magnus also reuses its one-period coefficients, which are polynomials in the envelope amplitude.

These are medians of three warm runs on an Apple M4 with Julia 1.13.2, QuantumToolbox 0.52.0 and one BLAS thread. The first-gate timer includes SQT numerical plan construction wherever the method calls `SymbolicQuantumTheory.compile`. It excludes package loading, the initial Julia JIT compilation, reusable algebra declarations and plotting.


For the analytic SW rows, the notebook also measures the cost when the pulse is already specified. Fourth order took **12.3 ms** to build the operators and evolve a gate from the device parameters and a known pulse, with no charge eigensolve. The reusable fourth-order formula took **9.85 ms** to derive. The main comparison assumes the formulas are available and includes the common pulse calibration.

![First-gate and next-pulse times for the reference, reduced models and Floquet–Magnus orders.](assets/transmon-workflow.svg)

For $k$ pulse trials with comparable propagation costs, the total cost is approximately $T_{\mathrm{first}}+(k-1)T_{\mathrm{next}}$. Changing only an envelope can amortize setup. Changing the carrier, static Hamiltonian or model dimension can require new preparation. Compare accuracy across the range of pulses in a sweep before choosing a reduced model.

### Choose a workflow for an optimization

For a batch of 100 pulses, which models are worth trying? Each point below represents one workflow. A ring marks a **Pareto-optimal** choice. No other measured model can improve its time or error without making the other quantity worse. Look toward the lower left for small errors and short runs.

![Estimated time for 100 pulses versus logical gate RMS error relative to the charge model.](assets/transmon-workflow-tradeoff.svg)

A second question is how close each predicted gate is to an ideal X. A two-level model predicts a nearly perfect X because it omits excursions into higher states. Its gate is far from the charge reference. When choosing a simulation method, use the reference error to screen predictions before optimizing fidelity.

![Estimated time for 100 pulses versus infidelity to an ideal X.](assets/transmon-workflow-infidelity.svg)

### Set a time and accuracy budget

In the notebook, start by changing these four numbers. Here we allow five seconds for 100 trials, an RMS error of $10^{-6}$ per matrix entry and a minimum X fidelity of $0.996$.

```julia
choices = select_workflows(workflow_models;
    trials=100, budget_ms=5000,
    max_rms=1e-6, min_fidelity=0.996,
    include_derivation=true)
```

The result lists qualifying models in order of increasing estimated total time. An empty list means none met all the constraints. Include the derivation when starting fresh, or set `include_derivation=false` if the SW coefficients are available. The accuracy filters apply to the nominal pulse. For a large sweep, validate the selected method at additional amplitudes before relying on the optimizer's result.

With these settings **P6**, the six-level projection, leads at an estimated **1.46 s** for 100 trials. If $10^{-4}$ RMS is sufficient, **FM3** qualifies at about **0.15 s**. These estimates use one measured first gate and 99 repeats at the measured next-pulse cost. Small timing differences can change the ordering across runs.

![First-gate and next-pulse times across the dimension and cosine expansion sweeps.](assets/transmon-workflow-grid.svg)

## Measure a batch of smooth pulses

The previous plots estimate the cost of 100 trials using one typical
repeat. Now run all 100 gates. Keep the carrier and Gaussian shape fixed
and vary the calibrated amplitude from 90% to 110%. This is the case
where the scalar integrals can be reused.

Start by projecting the charge model onto its two lowest eigenstates.
Choose the phase of the excited state so $n_{01}$ is positive. In
angular-frequency units and with time in ns, the projected Hamiltonian is

$$
H_2(t)=\omega_{01}|1\rangle\langle1|
       + n_{01} A G(t)\cos(\omega t+\phi)\,X .
$$

Here $G(t)$ is the Gaussian with its endpoint value subtracted.
Use $D=\omega_{01}|1\rangle\langle1|$ as the static reference in the
[interaction picture](../guide/rotating.md#Keep-a-smooth-pulse-in-the-interaction-picture).
The frame changes each transition by a scalar phase. Both components
of the cosine remain in the calculation, including the rapidly
oscillating term. The gate is returned to the lab frame at the actual
pulse endpoints.

Two comparisons answer different questions.

- **How accurate is the expansion?** Integrate the same two-level model
  with QuantumToolbox `sesolve`. The difference measures the effect
  of truncating the series and solving for its scalar coefficients.
- **Is the model accurate enough?** Compare the projected evolution
  with the 101-state charge reference. Keeping more Magnus terms cannot
  restore paths through discarded transmon levels.

A new width, phase, detuning or duration can change the integrals.
The notebook checks these changes separately, including pulses that
end partway through a carrier cycle.

The notebook rebuilds the scalar integrals for each changed shape.
It also times a second-order solve with width as a runtime input.
At fourth order, keeping the width adjustable exceeded the default
limit of 4,096 scalar states for this waveform. The fixed-width
fourth-order calculation fits that limit. The separate `max_terms`
budget controls the size of the symbolic expansion.

### What dominated the gate error?

The measured batch starts with a prepared model. The first-gate column
starts from the circuit parameters and includes calibration, model
preparation and the first gate after Julia warmup.

| ID | Workflow | First gate (ms) | 100 more gates (ms) | Worst RMS to projected solve | Worst RMS to charge |
|---|---|---:|---:|---:|---:|
| 1 | Two-state `sesolve` | 56.4 | 1,314.54 | Reference | 0.05264 |
| 2 | Magnus, order 2 | 263.3 | 0.191 | 0.01168 | 0.05336 |
| 3 | Magnus, order 4 | 687.0 | 0.215 | 0.00259 | 0.05271 |

The same-model error covers the 100 amplitudes and seven validation
points. Charge error covers those seven points, including both amplitude
endpoints. The plot uses the worst fidelity to a lab-frame X across
the sweep and the validation points. Changing the pulse phase or ending
at a fractional carrier cycle can move even the exact gate far from X.

![Measured time for 100 gates versus charge error and X infidelity. IDs match the table.](assets/transmon-scalar-batch.svg)

On the nominal pulse, fourth order agreed with two-state `sesolve`
to $4.44\times10^{-5}$ RMS. At $+3$ MHz detuning, the error rose to
$2.26\times10^{-3}$. Both single-interval expansions missed the
$5\times10^{-4}$ same-model target across the full range. Tightening
the solver tolerances on the nominal pulse changed its fourth-order
gate by just $1.8\times10^{-10}$ RMS.

To test truncation error, the notebook repeats the two detuned cases
with two and four equal time intervals. Each step samples the same
Gaussian and carrier at the original lab time. Multiply later gates on
the left. The table above times one interval per pulse.

| Fourth-order RMS to two-state `sesolve` | One interval | Two intervals | Four intervals |
|---|---:|---:|---:|
| Carrier detuned by +3 MHz | 0.00226 | 0.0000184 | 0.00000536 |
| Combined changes including −4 MHz detuning | 0.00259 | 0.0000340 | 0.00000782 |

Two intervals brought both pulses within the same-model target.
We time both the extra preparation and the additional exponentials below.

**The two-level projection limits the accuracy here.** Even direct
two-state evolution missed the $10^{-4}$ charge-reference target.
For a device fit at this accuracy, check a larger projection first.
The fast amplitude sweep measures the cost of reusing a fixed pulse
shape. The second-order solve with variable width took about 85 ms
for a single gate in this run.

### Which pulse workflow should I reuse?

**For this pulse, use four-level direct evolution for a single gate and
four-level commutator-free propagation (CF4) for a longer amplitude sweep.**
Both met the two RMS targets. The direct solve was more accurate. CF4
was about nine times faster for 100 new amplitudes after preparation.

The first seven rows in the figure use two levels. Even the accurate
adaptive CF4 calculation gives almost perfect fidelity to X because
this model omits the higher levels. Look at its error against the charge
calculation before trusting that prediction.

![First gate and prepared batch times, worst RMS errors and nominal X fidelity for nine pulse workflows. Only the two four-level workflows pass both thresholds.](assets/transmon-pulse-workflows.svg)

#### What can we reuse?

For **two-level Magnus and Fer**, the drive height multiplies the
interaction-picture generator. Integrate the scalar coefficients once
on each half of the pulse, then reuse those coefficients at new heights.
Two-step Magnus took **4.47 ms for 100 amplitudes**, with worst RMS
$3.40\times10^{-5}$ against two-level direct evolution. It still missed
the charge target by more than two orders of magnitude.

For **four-level CF4**, we project both the charge operator and the
drift onto the lowest four charge eigenstates. We keep the lab-frame
drift fixed while varying the drive. The compiled step takes its two
endpoints and the new amplitude. The following excerpt uses the
notebook's four-level model and projected matrices.

```julia
step = commutator_free(pulse; order=4)
plan = SymbolicQuantumTheory.compile(step, model, bindings;
               free_parameters=(left, right, height), storage=:dense)
steps = max(1, ceil(Int, 10 * T * abs(ω) / (2π)))
gate(value) = propagate(plan, (0.0, T), value; steps)[1:2, 1:2]
```

The nominal pulse takes 1,040 steps. Doubling that grid reduced the
RMS difference from four-level `sesolve` from $5.93\times10^{-5}$ to
$3.73\times10^{-6}$. The combined holdout showed the same reduction.
Check the grid again if you change the device or pulse range.

#### When does preparation pay off?

| Four-level method | Prepare (ms) | First evaluation (ms) | Total to first gate (ms) | Next 100 gates (ms) | Worst RMS to charge | Nominal X fidelity |
|---|---:|---:|---:|---:|---:|---:|
| QuantumToolbox `sesolve` | 55.3 | 28.0 | 83.3 | 2,801 | 0.00000785 | 0.99691939 |
| Fixed CF4 | 175.5 | 80.9 | 256.4 | 310 | 0.0000647 | 0.99691926 |

The extra 173.2 ms at the first gate bought a saving of about 24.9 ms
per subsequent amplitude. That puts the estimated crossover at **eight
gates** with the same pulse shape. For identical pulses a dictionary
lookup was cheaper than either calculation.

Passing the compiled step directly to `propagate` lets it keep the
intermediate matrices at a fixed size. The notebook checks this against
an explicit matrix product on the same 1,040 intervals. The two full
gates differed by $1.44\times10^{-14}$ in Frobenius norm. The warm
`propagate` call allocated **7,376 bytes** versus 9.90 MB for the
explicit product. Across 100 prepared logical gates, CF4 allocated
0.77 MB and direct evolution allocated 1.42 MB. These are cumulative
allocations. They exclude setup and do not measure peak memory.

The first-gate measurement includes rebuilding the 101-state calibration
after Julia warmup. The batch measures 100 new heights from 90% to 110%
of nominal. Validation reuses the endpoints and adds five changed pulses
outside the timing window. A method passes if its worst phase-aligned
RMS is at most $5\times10^{-4}$ against its own direct model across the
sweep and validation set, and at most $10^{-4}$ against the 101-state
reference on the seven validation points. The notebook also reports
the raw matrix differences before phase alignment. All scores use the
unnormalized logical block.

These are local measurements on an Apple M4 with one BLAS thread,
Julia 1.13.2 at `-O0`, StaticArrays 1.9.26, QuantumToolbox 0.52.0, SciMLBase 3.63.5 and
OrdinaryDiffEqTsit5 2.2.0. Compare methods within this run. Compiler
settings and system load can change the timing substantially.
