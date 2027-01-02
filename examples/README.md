# Worked notebooks

Start with [Bell correlations](bell_correlations.ipynb) for a first quantum calculation or [the transmon spectrum](transmon_spectrum.ipynb) for a symbolic approximation. Each notebook stands alone. Change a value under **Parameters** and rerun the cells below it. Fold a calculation to keep its result in view.

## Run a study

Use a Julia kernel compatible with this checkout. The studies were checked with Julia 1.13.2. Install the project dependencies once from the repository root.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Open a notebook in VS Code or IJulia with the working directory set to the repository root or `examples/`. Run from the top. The first calculation in a fresh Julia session includes compilation.

**Pulse sweep** uses SciMLBase and OrdinaryDiffEqTsit5. **Transmon X gate** uses QuantumToolbox. For both, run this once in Julia from the repository root and select the `sqt-notebooks` environment in VS Code.

```julia
import Pkg
Pkg.activate("sqt-notebooks"; shared=true)
Pkg.develop(path=pwd())
Pkg.add(["Symbolics", "SciMLBase", "OrdinaryDiffEqTsit5", "QuantumToolbox"])
```

For IJulia, install a kernel from the same session and select **Julia SQT**.

```julia
Pkg.add("IJulia")
import IJulia
IJulia.installkernel("Julia SQT", "--project=@sqt-notebooks")
```

The X-gate study repeats several full charge-basis solves. Its timings depend on your machine. The [original benchmark](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb) includes the extended comparisons used in the [gate article](../docs/examples/transmon-x-gate.md).

## States and operators

- [Bell correlations](bell_correlations.ipynb) · Rotate one measurement axis and watch the joint probabilities change while both qubits remain locally random.
- [Angular momentum](angular_momentum.ipynb) · Follow a ladder to the edge of a multiplet and check the Casimir for integer and half-integer spin.
- [Coherent states](coherent_states.ipynb) · Reverse two displacements and identify the phase that distinguishes the two paths.
- [Maps and domains](maps_and_domains.ipynb) · Trace a composition and find the domain assumption needed to move an operator across an inner product.

## Circuits and dynamics

- [Transmon spectrum](transmon_spectrum.ipynb) · Compare a symbolic quartic approximation with a charge-basis calculation as the Josephson energy falls.
- [Tunable coupler](tunable_coupler.ipynb) · Predict where exchange cancels and locate the crossing in a multilevel flux sweep.
- [Driven qubit](driven_qubit.ipynb) · Transform a rotating-frame prediction back to the laboratory and compare it with direct evolution.
- [Pulse sweep](pulse_sweep.ipynb) · Reuse a prepared Magnus propagator across amplitudes and measure the error and time saved.
- [Transmon X gate](transmon_x_gate.ipynb) · Compare model preparation, gate time and agreement with a charge-basis reference for one Gaussian pulse.

## Many-body systems and error correction

- [Lattice transport](lattice_transport.ipynb) · Close a chain into a ring and check its response against a flux twist.
- [Anyon exchange](anyon_exchange.ipynb) · Compare a scalar exchange phase with the action of Fibonacci braids on a fusion space.
- [Toric code](toric_code.ipynb) · Count logical qubits on a torus and predict which checks detect a single-edge error.

For shorter calculations, see the [worked articles](../docs/examples/index.md). The [Usage Guide](../docs/guide/index.md) covers individual operations and [Core](../docs/core/index.md) explains the underlying mathematics.
