# Control flow in `@procedure`

The three-mode approximation builds a single substitution dictionary with
six entries, applies it simultaneously, then emits one Taylor expansion per
mode. The example notebook and saved recipe show the full calculation.
[Notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/procedures.ipynb) · [YAML](../../test/fixtures/procedures/multimode_procedure.yaml)

## Construction and execution

Control flow builds the ordered steps before the Hamiltonian is transformed.
In `@procedure name begin … end` construction happens at definition or load.
In `@procedure name(q) begin … end` construction happens on each call with
the supplied algebra instance. Both receive the Hamiltonian as the first
argument when called.

A loop can update a dictionary created locally with `Dict(...)`. Each step
captures its dictionary arguments when emitted. Loop indices and new
iteration variables stay local. Conditional branches select their steps
using a concrete Boolean. Histories record the emitted steps in order.

## Saving and replaying

Straight-line declarations retain YAML version 1. Version 2 stores loops,
indexed dictionary writes and branches as structured records so reloading
with a different set of mode bindings can build a different step list.
Portable loops use tuples, vectors, finite integer ranges or `eachindex`
over matching tuples and vectors.

The loader checks syntax in every branch and resolves required names
before building the callable. It interprets the declaration with explicit
bindings and a work limit on expansion. A save validates the round trip
before writing the file.

Coverage includes one through three modes, both outcomes of conditionals,
dictionary snapshots, invalid declarations and version 1 compatibility.
