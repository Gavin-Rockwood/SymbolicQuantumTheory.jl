# Start

SymbolicQuantumTheory.jl lets you declare a quantum system in Julia and calculate with its states and operators. Start with a qubit and check which state a flip produces.

## Install

Clone the [repository](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory) and run these commands from its root.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

## Flip a qubit

A qubit has two basis states, written $|0\rangle$ and $|1\rangle$. The operator $\hat X$ interchanges them. The action `z(1 - n)` says which state you get when the input label is `n`.

```@example start
using SymbolicQuantumTheory

@algebra Qubit begin
    @operator X :unitary
    @basis z(n ∈ 0:1) begin
        @action X => z(1 - n)
    end
end

flipped = simplify(Qubit.X * Qubit.z(0))
@assert flipped == Qubit.z(1) # hide
flipped
```

The result is the ket with label $1$. Multiplication writes the action and `simplify` applies the declared rule.

Predict the result when the input is $|1\rangle$, then check it.

```@example start
simplify(Qubit.X * Qubit.z(1))
```

The flip returns $|0\rangle$. You can now [declare a system of your own](quantum.md), [calculate a qubit measurement](../examples/qubit.md), or [see how the underlying maps compose](../core/maps.md).

## Usage Guide

Start with a single system, then combine systems and choose how to calculate with them. Each article runs independently in Julia.

### Declare a system

- [Quantum expressions and algebras](quantum.md) declares operators, their properties, and their actions.
- [Bases and eigenfamilies](states.md) explains which state labels and overlaps an algebra supplies.
- [Independent systems and maps](systems.md) combines local operators and states on labelled factors.
- [Boson and fermion modes](many-body.md) uses occupation profiles and indexed ladder operators on a single system.

### Calculate with states

- [Measurements](measurements.md) computes expectations and outcome probabilities.
- [Basis changes and operator matrices](representations.md) converts coordinates and selects finite matrices.
- [Free indices and resolutions of identity](sums.md) uses symbolic sums over state labels.
- [Density operators and partial traces](density.md) describes mixtures and subsystems.

### Transform an expression

- [Rewriting operator expressions](rewriting.md) expands, factors, substitutes, selects and orders terms.
- [Operator functions and Taylor series](operator-functions.md) compares exact eigenstate actions, numerical evaluation and series truncation.
- [Reusable procedures and YAML](procedures.md) extracts a transmon's frequency and anharmonicity, then saves the calculation for another session.

### Hamiltonian transformations

- [Change Hamiltonian frames](frames.md) applies a unitary and its time derivative, then compares two series expansions.
- [Rotating frames and frequency cutoffs](rotating.md) tracks shifted frequencies and shows how a cutoff selects terms.
- [The Fer expansion](fer.md) turns a changing drive into an ordered product of rotations and checks their order against direct evolution.
- [Commutator-free propagation](commutator-free.md) compares two ways to sample a drive, refines the grid and shows how undersampling can fool an error estimate.
- [Floquet–Magnus and micromotion](floquet.md) reuses a single cycle to predict a gate that starts and ends at arbitrary drive phases.
- [The van Vleck expansion](van-vleck.md) separates the slow Hamiltonian from a periodic change of basis and checks the result against an exact qubit gate.
- [Effective Hamiltonians](effective.md) compares Schrieffer–Wolff transformations with perturbation theory for isolated and resonant states.

For a complete physical calculation, start with [qubit measurement](../examples/qubit.md) or [the oscillator vacuum](../examples/oscillator.md). For the mathematical objects used in the calculations, see the [Core guide](../core/index.md).
