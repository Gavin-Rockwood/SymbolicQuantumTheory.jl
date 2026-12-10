# Examples

Run scripts from the project root with `julia --project=. examples/<name>.jl`.

| Example | Demonstrates |
| --- | --- |
| [typed_algebras.jl](typed_algebras.jl) | Typed morphisms, abstract relations, scoped strategies, and checked Pauli matrix representations |
| [pauli_and_rules.jl](pauli_and_rules.jl) | Pauli products and scoped custom rules |
| [states_and_traces.jl](states_and_traces.jl) | State overlaps, angular action, and partial traces |
| [formal_fields.jl](formal_fields.jl) | Bound sums, integrals, and labeled modes |
| [continuous_space.jl](continuous_space.jl) | Canonical representations and number, quadrature, and coherent states |
| [perturbative_similarity.jl](perturbative_similarity.jl) | Prescribed generator through cubic order, hand-derived commutators, and a matrix residual check |
| [SymbolicQuantumTheory.ipynb](SymbolicQuantumTheory.ipynb) | Interactive tour of the same public API |

Start the notebook kernel in the project root or `examples/`; its first cell
activates the project. The specialized state factories are `fock_state`,
`position_state`, `momentum_state`, and `coherent_state`.

The tour includes identity-display and state-notation examples. All identities
display as `𝕀` without space qualifiers. Number,
quadrature, coherent, and custom-family states demonstrate the shared notation
metadata in terminal and rich notebook output.

The composite-systems section compares compact space labels with
`QuantumDisplay(expr; explicit=true)` and demonstrates supplying a full space
through `QuantumDisplay(expr; space=...)` without changing the operator's signature.

The analytic-tools section demonstrates `normalform`, commutators,
anticommutators, and nested commutators, including associative cancellation,
oscillator powers, and Jacobi's identity. The composite examples also distinguish
actual embedding with `normalform(expr; space=...)` from display-only context.
Assertions check the examples when the notebook is run from top to bottom.

`showresults` emits a single `aligned` LaTeX math block with each label beside its
value. Math uses the existing Latexify recipes; labels and ordinary values are
escaped text inside the math block. A separate plain-text fallback uses native
expression printing. Labels are
not written to a separate stdout stream, so notebook output buffering cannot
separate them from their results.

The final analytic sections demonstrate local `power_series`, general exponential
conjugation, and static `schrieffer_wolff`. The SW examples include fourth-order
two-level energy shifts, a dispersive spin–oscillator Hamiltonian, and drives
transformed with the same generator. See the [SW guide](../docs/src/schrieffer_wolff.md)
for block selection and solver extension contracts.

The nonlinear-oscillator section demonstrates occupation-function shifts,
number-state evaluation, second-order driven Kerr SW, the harmonic limit,
transformed drive components, occupation-gap conditions, and a deliberately
rejected resonance. The compact energy-shift formula is checked against the
computed expression before display.

The multimode section covers coordinate-specific shifts, joint number states,
exchange-coupled nonlinear oscillators and a transformed occupation observable.
The time-dependent section fixes the state/frame convention explicitly, checks
the derivative connection sign, derives harmonic driven-spin SW, and rejects a
drive resonance. Frame transformations and generator solving remain separate APIs.

The final example combines a harmonic exchange drive with the multimode occupation
solver and prints the resulting frequency-shifted occupation-gap conditions.

The retained-transition section compares partial and full elimination at a
spin–oscillator resonance, shows the counter-rotating correction and transformed
drive, retains a resonant harmonic drive, and eliminates coupler-changing
transitions in a three-mode analytic reference model. The linked QuantumDevices
roadmap identifies the remaining multilevel-transmon and shaped-control work.

The prescribed similarity example takes `H=H0+y*V` and `S=y*S1+y^2*S2`.
It checks all coefficients through degree three, then verifies Hermiticity and
fourth-order residual scaling against direct two-level matrix exponentials.
The notebook places this bridge example between the general series and SW sections.

See [geometric_models.jl](geometric_models.jl) for finite weighted sections and the spin/oscillator model bridge.

[composite_models.jl](composite_models.jl) demonstrates occurrences, duality, sectors and partial trace.

[fock_models.jl](fock_models.jl) demonstrates finite CAR, cutoff boundaries and parity-safe lifts/embeddings.

[typed_calculus.jl](typed_calculus.jl) demonstrates formal series, finite states and shared SW/frame drivers.

- `theory_extensions.jl`: optional theory records, finite algebraic states and
  lattices, declared smeared fields, checked frame transport, independent locality,
  and contravariant polynomial/module maps. See the
  [future roadmap](../docs/development/future_roadmap.md) for unsupported extensions.
