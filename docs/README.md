# SymbolicQuantumTheory.jl documentation

SymbolicQuantumTheory represents spaces, maps, and quantum expressions in Julia. Use it to declare the mathematical structure of a system, evaluate symbolic expressions with local rules, and compute finite matrix representations.

From the repository root, install the project dependencies and start Julia in the project environment.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=.
```

```julia
using SymbolicQuantumTheory

H = HilbertSpace(:qubit; dimension=2)
ψ = ket(:ψ, H)
ψ' * ψ
```

The last line constructs a symbolic overlap. With a general ket, its value depends on the information available about the state.

Run each guide in a fresh Julia session and follow its code blocks in order.

1. [Spaces, maps, and local reasoning](guide/core.md) introduces the core objects and their rules.
2. [Quantum expressions and algebras](guide/quantum.md) defines operators, states, and independent systems.
3. [Measurements](guide/measurements.md) computes expectations and projection probabilities.
4. [Basis changes and operator matrices](guide/representations.md) converts coordinates and selects finite matrix entries.
5. [Diagrams](guide/diagrams.md) shows map paths and the structure of an expression.

The [notebook collection](../examples/README.md) includes material from the live implementation. The guides link to notebooks within their coverage.

The [V1 documentation](history.md) preserves the original package material. Its source and examples live under [V1](../V1).

This edition covers the [quantum roadmap](../plan/quantum/roadmap.md) through milestone B.

## Maintaining this guide

Keep the guide a few features behind the implementation while APIs settle.
Preserve the historical pages at their existing paths.

## Build and preview locally

From the repository root, build the site and start a loopback-only preview.
This command uses Julia, Node.js 20 or later, and npm. The first build installs dependencies for the isolated docs project and the npm lockfile.

```sh
sh docs/preview.sh
```

Open `http://127.0.0.1:8000/` and press Ctrl+C in the terminal to stop the server.
To use a different port, pass it as an argument, for example `sh docs/preview.sh 8001`.
Rerun the command after editing the guides to rebuild the HTML. VitePress renders the diagrams page’s equations at build time.

To generate the static VitePress site under `docs/build/final_site/` without starting a server, run the builder with the
isolated documentation project.

```sh
julia --project=docs --startup-file=no docs/make.jl
```
