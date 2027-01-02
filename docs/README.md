# Maintain the documentation site

The [home page](index.md) introduces the package. The [Start tutorial](guide/index.md) opens the Usage Guide and is followed by its [article directory](guide/index.md#Usage-Guide). [Core](core/index.md) and [Examples](examples/index.md) have their own landing pages. Edit the articles in Markdown and use [the page inventory](pages.jl) to change navigation or reading order.

Use a named Documenter example block for runnable Julia. Use the same name throughout one article and a distinct name on every other page. Import the modules and define any declarations the article needs in those blocks. Add assertions to check the calculation and use `# hide` for assertion lines readers do not need to see.

To compare two expressions, end one block with the first expression and start a second block with the same name for the other. Explain what to compare between the blocks. An intermediate `display(...)` can print to the build log while only the final result appears on the page.

The builder runs the checked-out Julia package and passes the executable article output to VitePress. The [notebook collection](../examples/README.md) remains a separate runnable resource. Historical documentation and previously published downloads have their own build paths.

## Reproduce the coupler figure

The [tunable coupler article](examples/coupler.md) runs the small symbolic calculation on every build. The numerical sweep uses a [standalone Julia script](examples/assets/coupler_figure.jl) and standard libraries. From the repository root, regenerate the [exchange plot](examples/assets/coupler-exchange.svg) with

```sh
julia --startup-file=no docs/examples/assets/coupler_figure.jl
```

The script checks convergence and the location of each zero. When changing the model, compare the printed crossings and residuals with the table in the article and keep the script, figure and text together.

## Reproduce the transmon gate comparison

The [original Gaussian X gate benchmark](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/transmon_x_gate.ipynb) contains the complete calculation and all plotting code for the [article](examples/transmon-x-gate.md). Use the linked revision of the package and run the benchmark from the top to reproduce the QuantumToolbox simulations, the Schrieffer–Wolff and Floquet–Magnus expansions and the timings. The site build uses the saved figures so that the build machine does not determine the published timings.

To refresh the figures in `docs/examples/assets/`, save the gate and convergence plots as `transmon-gates.svg` and `transmon-convergence.svg`. Use `transmon-workflow.svg` for the timing overview and `transmon-workflow-grid.svg` for the full table. The two time comparisons use `transmon-workflow-tradeoff.svg` for charge-reference error and `transmon-workflow-infidelity.svg` for ideal-X infidelity. Update the software versions, machine and measured examples alongside the figures.

Save the two-level scalar sweep as `transmon-scalar-batch.svg` and the final two- and four-level comparison as `transmon-pulse-workflows.svg`. The SVG text is available as `a5_tradeoff_figure(a5_rows).markup` and `c3_comparison(c3_rows).markup`. Use the same run for the figure, timings and crossover estimate in each section.

## Build and preview locally

Run this command from the repository root. It needs Julia, Node.js 20 or later, and npm.

```sh
sh docs/preview.sh
```

Open `http://127.0.0.1:8000/` and press Ctrl+C to stop the server. Pass a different port as an argument, for example `sh docs/preview.sh 8001`. Rerun the command after editing an article to regenerate its output.

Build the static site under `docs/build/final_site/` without starting a server.

```sh
julia --project=docs --startup-file=no docs/make.jl
```

Reproduce the GitHub Pages subpath build locally.

```sh
DOCS_BASE_PATH=/SymbolicQuantumTheory julia --project=docs --startup-file=no docs/make.jl
```

The first build installs dependencies from the Julia projects and the npm lockfile. Documenter runs with the documentation project active and loads SymbolicQuantumTheory from this checkout.

## Publish with GitHub Pages

In repository settings under **Pages**, select **GitHub Actions** as the publishing source. If the `github-pages` environment restricts deployment by branch, allow `main`. The documentation workflow publishes pushes to `main` and can also run manually from that branch. GitHub Pages supplies the base path to VitePress.
