# Documentation rebuild

The [VitePress site](../docs/README.md) has a homepage, four [header links](../docs/pages.jl) and 44 articles. A reader should be able to finish any calculation on the site without opening Jupyter.

## Feature update

Once readers have built a Hamiltonian, how can they decide which terms to retain and check the approximation? Begin with the choice of frame. Then use the same convention to explain how Schrieffer–Wolff (SW) chooses a frame perturbatively.

The [page inventory](../docs/pages.jl) now has fourteen Usage Guide articles, ten Core articles and nineteen Examples. The [migration inventory](#migration-inventory) accounts for the 58 notebooks in the earlier rebuild. The four phases below describe the earlier transformation and circuit articles.

| Reading path | Guide | Worked example |
| --- | --- | --- |
| Indexed operator families | [Guarded relations](../docs/guide/rewriting.md#Use-a-guarded-relation) | [Local spin commutators](../docs/examples/indexed-spins.md) |
| Occupations and symbolic site sums | [Boson and fermion modes](../docs/guide/many-body.md) | [Hopping on a chain and a ring](../docs/examples/lattice-hopping.md) |
| Independent operator indices | [Sites and spin](../docs/guide/sums.md#Sum-over-sites-and-spin-labels) | Sum over destinations and spin, then fix a size and expand four terms. |
| Exchange and occupation | [Exchange angle and occupation cap](../docs/guide/many-body.md#Choose-an-exchange-angle-and-occupation-cap) | [Compare the multiparticle ladder with a diagonal phase matrix](../docs/examples/anyon-exchange.md) |
| Particle totals and rectangular blocks | [Selecting states for a matrix](../docs/guide/many-body.md#Select-particle-occupations-for-a-matrix) | [Keep the intermediate vacuum and compare three commutators](../docs/examples/occupation-sectors.md) |
| Braid words and representations | [Guarded relations](../docs/guide/rewriting.md#Use-a-guarded-relation) | [Compare the same braid word in two representations](../docs/examples/braid-words.md) |
| Exchange beyond occupation labels | [Choosing model data](../docs/guide/many-body.md#Choose-the-information-your-model-needs) | [Fibonacci braids](../docs/examples/fibonacci-braids.md) |
| Exact frame to frequency selection | [Frames](../docs/guide/frames.md) and [rotating frames](../docs/guide/rotating.md) | [Driven qubit](../docs/examples/rwa.md) |
| Solve for a generator | [Effective Hamiltonians](../docs/guide/effective.md) | [Dispersive pair](../docs/examples/dispersive.md), [retained exchange](../docs/examples/exchange.md), [driven SW](../docs/examples/driven.md) and [Kerr shifts](../docs/examples/kerr.md) |
| Exact functions and local rules | [Operator functions](../docs/guide/operator-functions.md) and [algebras](../docs/guide/quantum.md) | [Displacement](../docs/examples/displacement.md) |
| Oscillator approximation to circuit calculation | [Rewriting](../docs/guide/rewriting.md) and [local assumptions](../docs/core/relations.md) | [Quartic transmon](../docs/examples/transmon-expansion.md) and [flux-tunable coupler](../docs/examples/coupler.md) |

### Phase 1. Choose a frame and see what rotates

Use a single driven two-level system across the three articles. Each page declares the system locally so a reader can start anywhere. Start with the two energy levels and predict which frequency should become small near resonance.

| Page | What the reader does | Check in the article |
| --- | --- | --- |
| `guide/frames.md` | Transform an observable and the Hamiltonian with the same unitary. Supply a derivative, then compare a nested commutator expansion with a generator expansion in a small parameter. | Recover the sign of the frequency shift by hand. Check the transformed operator and Hamiltonian against two-by-two matrices through second order. |
| `guide/rotating.md` | Use `rotating_frame` to determine each shifted frequency. Apply `rwa(...; report=true)` as a separate decision and inspect `kept` and `dropped`. | Show the static term and a fast pair. Vary the cutoff, recover the original rotating Hamiltonian from both parts and explain what happens when a symbolic frequency cannot be classified. |
| `examples/rwa.md` | Follow a drive from the laboratory frame to a detuned static Hamiltonian. Mark exactly where the approximation enters. | Compare the kept matrix with the [rotating-frame notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/rotating_frame_rwa.ipynb). Predict what changes on resonance. |

Introduce the [frame convention](quantum/hamiltonian_transformations.md#exact-frames) on the first page. For a state $|\phi\rangle=U|\psi\rangle$, the positional argument is $W=U^\dagger$. Compare `transform(A, W)` with `frame_transform(H, W; derivative=dW, hbar=ħ)`.

$$
\begin{aligned}
\hat A_{\mathrm{frame}}&=W^\dagger \hat A W,\\
\hat H_{\mathrm{frame}}&=W^\dagger \hat H W-i\hbar W^\dagger\dot W.
\end{aligned}
$$

Omitting `derivative` selects a static frame. Add the derivative term once to the total Hamiltonian. Explain that `lie_transform(A, S; order=n)` counts commutators, while `transform` and `frame_transform` with `generator=S, parameter=g` count powers of $g$. Include a generator containing both first and second powers so readers can see the distinction. Match the [frame tests](../test/quantum/canonical/frames.jl) and [harmonic tests](../test/quantum/canonical/rotating_frames.jl). Explain why `rotating_frame` needs finite harmonic content and known commutator gaps. A chosen frequency cutoff does not prove that an approximation is accurate.

### Phase 2. Solve for a generator

Open `guide/effective.md` with a two-state exchange. Write $H=H_0+gV$, identify the part of $V$ to remove and cancel it at first order. Follow one virtual transition to its second-order energy shift. Only then introduce `schrieffer_wolff(H0, V; parameter=g, order=2)`. Show how the same generator dresses a measured operator with `transform(A, sw)` and reproduces the Hamiltonian with `frame_transform(H0, V, sw)`.

Give readers a short decision table tied to the [solver contract](../src/quantum/formalisms/canonical/transformations/schrieffer_wolff.jl).

| Available information | Calculation | Worked check |
| --- | --- | --- |
| Known commutators and provably nonzero gaps | Algebraic SW, with `conserve=(N,)` when a charge selects retained transitions | In `examples/exchange.md`, compare eliminating exchange with retaining it. Check that pair creation and annihilation leave the retained sector. |
| Complete finite orthonormal basis with diagonal $H_0$ | Supply `basis`, optionally `labels` and `blocks` | In `examples/dispersive.md`, compare level shifts and a dressed observable with direct matrix conjugation at small coupling. |
| Static single oscillator and selected number states | Supply `occupation=(basis=mode.number, levels=(0, 2))` | In `examples/kerr.md`, draw the virtual paths from 0 and 2. Check that the transition through 3 contributes even though 3 was not requested. |
| Finite harmonic drive and static $H_0$ | Supply `time=t` to algebraic SW | In `examples/driven.md`, derive $\Delta-\hbar\nu$, vary the drive through resonance and show why a resonant term stays in the default retained sector. |

Read a `SchriefferWolffResult` alongside the expansion. Show `generator`, `effective_hamiltonian`, the degree offset between `generator_coefficients[n]` and `hamiltonian_coefficients[n+1]`, and `discarded_order`. Demonstrate the default second order and a small fourth-order check. State the supported orders 1–4, the meaning of `max_terms` for each calculation and the separate replay requirement for a numeric parameter. Contrast a proven zero gap with an unknown gap. A nonzero denominator allows the algebraic operation but can still be too small for a reliable expansion.

Use the [static](../test/quantum/canonical/schrieffer_wolff.jl), [driven](../test/quantum/canonical/driven_sw.jl) and [occupation](../test/quantum/canonical/occupation_sw.jl) tests for expected values. Include one observable comparison and one failed assumption with its remedy in each method where relevant.

### Phase 3. Fill gaps in existing calculations

Add `guide/operator-functions.md` beside [rewriting](../docs/guide/rewriting.md). Follow $\cos(\hat N)|2\rangle$ from a held operator function to an exact scalar and then a decimal using `numerical`. Compare `sin`, `cos` and `exp` on eigenstates. Show why `power_series` changes an approximation order while `expand` distributes products. Link to one worked example of selecting a single occurrence with `at`.

Add `examples/displacement.md`. Start with the same vacuum written in two families. Use `Boson.D(α)`, the phase from two displacements and a check of the annihilation eigenvalue. Explain why identifying the two vacua gives no general rule for overlaps between the two families.

Review the remaining public surface against [the exports](../src/SymbolicQuantumTheory.jl) and the operators and macros that readers use without importing a new name. Keep detailed options in short tables next to a calculation. Do not require an article per type.

| Existing pages | What to add or check |
| --- | --- |
| Expressions, states and systems | Explicit `@formalism` and the default, scoped operators and properties, generic kets versus labelled states, programmatic families and overlaps, automatic and held adjoints, and the different purposes of `interpret` and `generate_map`. Show one dimension mismatch and its correction. |
| Rewriting and ordering | Shared Symbolics bindings, commutators and anticommutators, symbolic powers, coefficient collection, operator replacement across spaces and endpoint checks. Compare `set_zero`, `exact=true`, wildcards and `keep_only` on the same polynomial. Show that removing a linear term can leave the number operator intact. |
| Measurements and matrices | Normalization and phase conditions, basis order, multi-label selections, overlaps and incomplete projections. Check a matrix element by hand. |
| Sums, density and traces | `rename_index`, free indices and `delta` contraction with and without membership facts. Compare `@trace` with a held trace, `Spec`, simplification and explicit expansion. Show the surviving subsystem after `ptrace`, pending `density_conditions` and the finite Hermitian basis required by `spectral_function`. |
| Core spaces, maps, products and relations | Structure queries, signatures, projections, concrete evaluation, pending versus contradicted conditions, guarded division, local positivity and exact powers. Show what remains when a needed assumption is removed. |
| Core linear maps, algebras, adjoints and tensors | Field and linearity checks, duals and Riesz maps, boundedness and dense domains, parameterized rules, operator properties, indexed embedding and identity factors. Keep these calculations independent of quantum declarations. |
| Core diagrams | Read the same map as a signature, a path and a structure diagram. Give a compact depth setting and show where Mermaid, TikZ and text output are useful. |

### Phase 4. Connect the circuit calculations

1. **How does a cosine become a quartic oscillator?** Add `examples/transmon-expansion.md`. Begin with one mode and derive the zero-point scales. Substitute into the charge Hamiltonian, truncate the cosine and order the operators. Calculate the diagonal gap $\sqrt{8E_C E_J}-E_C$ and show a nonzero off-diagonal element. Explain why that gap is a first-order estimate. Work through one two-mode coefficient using [positive powers](core/exact_scalars.md#positive-bases-and-powers) and check opposite signs for exchange and pair creation. Keep the article independent of personal demo files.
2. **Can a tunable coupler switch off exchange?** Add `examples/coupler.md`. Start from the two competing paths, derive the finite block SW result, compare with RWA, then plot exchange against flux and locate the cancellation. Report units, cutoffs, state identification and convergence beside the numerical comparison. Distinguish the four-state block calculation from the multilevel calculation. Keep a direct nonlinear three-mode algebraic solve out of the example until it has its own verification.

The [research notebook](https://github.com/Gavin-Rockwood/SymbolicQuantumTheory/blob/5229fc0b0422605c2f4c9ba266fb7e37d1d8626e/examples/flux_tunable_transmon.ipynb) supplies the model. The [figure script](../docs/examples/assets/coupler_figure.jl) independently checks the multilevel comparison and regenerates the [SVG](../docs/examples/assets/coupler-exchange.svg). The site build runs the small symbolic example and uses the saved SVG. It needs neither a notebook kernel nor saved cell output.

## The four top-level links

| Link | Destination | What the reader finds |
| --- | --- | --- |
| Start | `/guide/` | Install the package, run a first calculation and choose where to go next. |
| Usage Guide | `/guide/#Usage-Guide` | Choose an article, from declaring an algebra to computing observables and transforming Hamiltonians. |
| Core | `/core/` | Learn the mathematical objects, their assumptions and the operations they permit. |
| Examples | `/examples/` | Follow a physical question through a calculation, inspect the result and change one assumption. |

The site title returns to the [homepage](../docs/index.md) at `/`. Use the VitePress home layout there, with a short description, a direct route to the first calculation and links to worked examples. Keep the four header links in this order. Start is the first entry in the Usage Guide sidebar. Keep search and GitHub as utilities. Put the V1 archive in the footer and keep its historical pages available.

**Start** should get to a result in one screen after installation. Show an algebra for a qubit, apply `Qubit.X` to `Qubit.z(0)` and display the flipped state. Offer a path to declaring a system, a worked qubit measurement and the mathematics of maps. The quantum path should require no prior reading in Core.

**Usage Guide** owns the syntax and behavior of every quantum feature. Use small runnable examples and explain what stays symbolic. Group the sidebar by declaring systems, calculating with states, and transforming Hamiltonians. Link to the relevant Core article at the point where a domain, pairing or tensor assumption matters.

For instance, teach `@algebra`, operator properties, `QExpr` products and `simplify` in the first guide article. Add operator families, parameterized rules and `@identity` there as they settle, then use them in the coherent state example. Explain `generate_map` in the guide and link to the mathematical definition of composition in Core. Give readers who know the API a direct route from the Examples index to the calculation.

**Core** starts with spaces, points and maps and builds toward linear structure, adjoints and tensor products. Use the core API on its own. For example, the tensor article explains factor labels with maps on two spaces. The two-transmon article applies the same idea with quantum expressions. This keeps the mathematics portable if Core moves to its own package.

**Examples** opens with a few approachable questions, then groups articles by physical topic. Start with spin and measurement, oscillators and circuits, and composite systems. Add dynamics and effective Hamiltonians as those articles land. Each entry gives the question and one sentence about the result. Keep implementation phases and notebook filenames out of the reader navigation.

## How every article should teach

Write for someone meeting this idea for the first time. This applies to Start, Usage Guide, Core and Examples, including the research articles. Each article should answer one question.

1. **Give the reader a reason to care.** Open with a concrete problem and say what the reader will be able to do by the end. Name any prerequisites and link to a short explanation.
2. **Start small.** Pick an example the reader can work through by hand. Follow the same example as the idea becomes more general. In Core, show where a definition helps before stating it formally.
3. **Explain one step at a time.** Introduce each symbol in words. Say what the next calculation will tell us. Show the intermediate step that connects two equations, especially when a sign, operator order or approximation matters.
4. **Read the result together.** Put a short Julia block beside its output. Explain which part to look at and what it means physically or mathematically. For a figure, identify the axes and walk through one feature. If an expression stays symbolic, explain which information is missing.
5. **Give the reader a chance to predict.** Change one input or assumption, invite a prediction, then show the answer and reasoning. End with the main takeaway in ordinary language and a useful next step.

Use descriptive headings and direct sentences. Avoid unexplained abbreviations and phrases like “obviously” or “it is easy to see”. Put longer proofs, implementation details and alternative methods in clearly marked optional sections. Keep the assumptions that determine whether a result is valid beside the result itself.

Keep short explanations and code together. Use qualified names such as `Boson.D(α)` and `Charge.charge(2)` throughout. Show hats on operators in equations. Move environment setup to Start. Omit kernel startup messages, timings, debugging cells and duplicated definitions within a page. Include all imports and declarations needed to run that page in a fresh session.

### Pilot article excerpt

#### Why does a finite cutoff break a unitary shift?

Imagine a system with two extra units of charge. Add one, then remove one. You expect to end up back at two. Why might a matrix calculation give zero instead?

Write $|n\rangle$ for the state with charge $n$. The shift operator $\hat S$ adds one unit. Its adjoint $\hat S^\dagger$ undoes that step. When every integer charge is available, we can follow the trip by hand.

$$
|2\rangle \xrightarrow{\hat S} |3\rangle
          \xrightarrow{\hat S^\dagger} |2\rangle.
$$

In Julia, `ℤ` means all integers. The `@action` line tells the package how the first arrow works. Since this shift is unitary, its adjoint is its inverse.

~~~julia
using SymbolicQuantumTheory

@algebra Charge begin
    @operator S :unitary
    @basis charge(n ∈ ℤ) begin
        @action S => charge(n + 1)
    end
end
~~~

Now keep just five charges, from $-2$ through $2$. This choice is the **cutoff**. Notice which state in the trip falls outside it.

First, let the system complete the trip before selecting the five rows and columns. Julia writes the adjoint as `Charge.S'`. The operator on the right acts first.

~~~julia
labels = -2:2
whole = operator_matrix(Charge.S' * Charge.S, Charge.charge; labels)
~~~

Next, make a five-state matrix `T` for just the first step. We can then use `T'` to try to come back. In both matrices the last row and column correspond to charge two, so `[end, end]` gives the amplitude to start and finish there.

~~~julia
T = operator_matrix(Charge.S, Charge.charge; labels)
whole[end, end], (T' * T)[end, end]
~~~

The result is `(1, 0)`. The first entry is one because the trip through charge three succeeds. The second is zero because `T` has no row for charge three. Its last column is all zeros. Once the first step gives the zero vector, applying `T'` still gives zero.

We can express the difference with a projection $\hat P$, which keeps the five chosen states and discards everything else. In the first line below the projection acts only at the ends of the trip. In the second it also acts midway.

$$
\begin{aligned}
\hat P\hat S^\dagger \hat S\hat P &= \hat P,\\
(\hat P\hat S\hat P)^\dagger(\hat P\hat S\hat P)
&= \hat P-|2\rangle\langle 2|.
\end{aligned}
$$

The term $|2\rangle\langle 2|$ picks out precisely the starting state whose return trip failed. Every other retained state has room to move up one step.

**Try a wider cutoff.** If we keep `-3:3`, what happens to the return trip from charge two? Rerun both calculations with the wider range and use `[end-1, end-1]` to follow the same charge. You should get `(1, 1)` because charge three is now available. Using `[end, end]` gives `(1, 0)` again, this time for charge three.

**Takeaway.** Widening the cutoff moves the boundary. Before trusting a finite matrix calculation, check whether the intermediate states it needs fit inside that boundary.

The [complete article](../docs/examples/charge-cutoff.md) continues to the finite transmon Hamiltonian and checks the lowest eigenpair against that matrix.

## Migration inventory

All four phases of the [feature update](#feature-update) are in the site inventory alongside the first two collections. Each notebook has one primary article or section. Three additional pages draw on the same material or on regression tests. Keep future pages out of navigation and search until they run independently.

### Usage Guide

| Article | Path under `/guide/` | Notebook material | Release |
| --- | --- | --- | --- |
| Declare a system and apply its operators | `quantum` | `canonical_roles`, `algebra_simplification` | First |
| Choose a basis or an eigenfamily | `states` | `multiple_bases`, `eigenfamilies` | First |
| Combine systems and inspect the resulting map | `systems` | `generate_map` | First |
| Work with indexed operators and sparse occupations | `many-body` | `two_fermion_modes` | Many-body |
| Calculate expectations and probabilities | `measurements` | `symbolic_measurements` | First |
| Change basis and construct a matrix | `representations` | `basis_change`, `operator_matrices` | First |
| Expand, factor, substitute and order operators | `rewriting` | `ordered_algebra`, `substitution`, `operator_ordering`, `operator_functions` | Second |
| Evaluate an operator function or truncate its series | `operator-functions` | Extends the rewriting article | Phase 3 |
| Work with free indices and resolutions of identity | `sums` | `identity_resolution` | Second |
| Trace out a system and characterize a mixed state | `density` | `finite_trace`, `mixed_state_statistics` | Second |
| Change Hamiltonian frames and inspect commutator closure | `frames` | `hamiltonian_frames`, `generator_frames`, `commutator_closure` | Phase 1 |
| Choose a rotating frame and a frequency cutoff | `rotating` | Companion to the RWA example | Phase 1 |
| Choose the generator and perturbation order for a Schrieffer–Wolff transformation | `effective` | `algebraic_exchange` | Phase 2 |

### Core

| Article | Path under `/core/` | Notebook material | Release |
| --- | --- | --- | --- |
| Choose spaces, properties and structures | `spaces` | `spaces_and_properties`, `structure_selection` | First |
| Evaluate and compose maps | `maps` | `points_and_evaluation`, `map_composition_and_signatures` | First |
| Reason with equations and domain requirements | `relations` | `local_relations`, `guarded_operations`, `symbolic_rules` | First |
| Construct products and pullbacks | `products` | `cartesian_products`, `pullbacks` | First |
| Work with vector spaces and linear maps | `linear` | `vector_spaces`, `linear_map_spaces` | First |
| Define composition rules and actions on points | `algebras` | `algebra_actions`, `operator_identities` | First |
| Understand inner products, projections and adjoint domains | `adjoints` | `inner_products`, `bounded_maps_and_adjoints`, `restricted_adjoints` | First |
| Identify tensor factors and compose maps | `tensors` | `tensor_actions` | First |
| Read map diagrams and inspect structure | `diagrams` | `map_diagrams`, `diagram_structure`, `structure_graphs` | First |
| Define traces and partial traces of linear maps | `traces` | `core_trace` | Second |

### Examples

| Article | Path under `/examples/` | Notebook material | Release |
| --- | --- | --- | --- |
| How likely is a qubit measurement outcome? | `qubit` | `qubit_measurement`, `spin_half` | First |
| Where do angular momentum ladders stop? | `angular-momentum` | `angular_momentum` | First |
| Why does a finite cutoff break a unitary shift? | `charge-cutoff` | `charge_shift`, `charge_cutoff` | First |
| How does a local operator act on two transmons? | `two-transmons` | `two_transmons` | First |
| How do bosons hop along a lattice? | `lattice-hopping` | `boson_hopping` | Many-body |
| How can two locally random measurements agree? | `bell` | `joint_measurement` | First |
| What happens when a ladder operator reaches the vacuum? | `oscillator` | `harmonic_oscillator` | First |
| How can a pure pair have mixed subsystems? | `bell#Reduced-state` | `bell_reduction` | Second |
| How does displacement change a coherent state? | `displacement` | `coherent_states` | Phase 3 |
| Which terms survive a rotating-wave approximation? | `rwa` | `rotating_frame_rwa` | Phase 1 |
| How does virtual exchange shift two qubit frequencies? | `dispersive` | `dispersive_pair` | Phase 2 |
| Which exchange terms should the transformation keep? | `exchange` | `retained_exchange` | Phase 2 |
| How does a drive change the effective Hamiltonian? | `driven` | `driven_sw` | Phase 2 |
| Where does the Kerr shift come from? | `kerr` | `dispersive_kerr` | Phase 2 |
| How does a cosine become a quartic oscillator? | `transmon-expansion` | Exact scalar and operator ordering regressions | Phase 4 |
| Can a tunable coupler switch off exchange? | `coupler` | `flux_tunable_transmon` | Phase 4 |

## Coverage boundaries

The guide uses the public constructors and queries in the context of calculations. For instance, [maps](../docs/core/maps.md) introduces `Maps(X, Z)` by making a map the input to a second map. [Adjoints](../docs/core/adjoints.md) explains why completeness and boundedness matter before using the adjoint. The [operator functions article](../docs/guide/operator-functions.md) uses the wildcard syntax `@...` directly.

The following exported types are left to a future extension reference. Their dispatch and storage details are useful when defining new structures or formalisms. Readers doing the calculations can use the operations in the linked articles.

| Extension topic | Types | Current example |
| --- | --- | --- |
| Spaces and structure selection | `AbstractSpace`, `AbstractStructure`, `NoStructure`, `GroupStructure`, `FieldStructure`, `AlgebraStructure`, `InnerProductStructure` | [Select a structure](../docs/core/spaces.md) |
| Maps and their spaces | `AbstractFunctionSpace`, `MapSpace`, `AbstractMap`, `ProductSpace`, `HomSpace`, `BoundedHomSpace` | [Compose maps](../docs/core/maps.md), [products](../docs/core/products.md) and [linear maps](../docs/core/linear.md) |
| Condition status type | `ConditionStatus` | [Distinguish established, contradicted and unresolved conditions](../docs/core/relations.md) |
| Implementing a formalism | `QuantumFormalism` | [Choose the canonical formalism](../docs/guide/quantum.md) |

## Publishing model

1. **Author the articles in Markdown.** Keep `examples/` as the runnable notebook collection. Give the site its own maintained narrative under `docs/guide/`, `docs/core/` and `docs/examples/`. Keep the public homepage in `docs/index.md` and build and publishing instructions in `docs/README.md`. Preserve `docs/src/` and `docs/development/` as historical material.
2. **Make the articles executable.** Use named Documenter example blocks sharing a session within an article. Isolate articles from each other. Run the checked-out package in the docs environment and verify that the VitePress writer preserves the math, diagrams and figures. Keep assertions with the worked calculation. Render only the results the reader needs. For expensive research plots, provide a reproducible Julia script and a checked figure with a numerical verification step. Avoid executing notebook files or trusting saved cell output during a site build.
3. **Use one page inventory.** Feed page order, section sidebars and previous/next links from the same list. Keep the notebook-to-article mapping as migration metadata. Update [the Julia builder](../docs/make.jl) to stage the three nested content directories and resolve article links and assets. Replace notebook scraping and raw file copying for the current guide with internal article links. Keep archive copying independent. Audit the build inputs in a clean checkout, since several local notebooks and the figure helper are currently untracked.
4. **Keep old entry points working.** Preserve `/guide/quantum`, `/guide/measurements` and `/guide/representations`, including existing anchors where feasible. Route `/guide/core` to `/core/`, `/guide/diagrams` to `/core/diagrams` and `/notebooks` to `/examples/`. Test both local URLs and the existing `.html` forms under the Pages base path. Keep `/history`. Exclude redirects from search. Preserve previously published raw downloads separately if existing URLs need them. The public guide should have no notebook link lists.
5. **Keep the publishing workflow.** Update the [theme configuration](../docs/theme/.vitepress/config.mts) and [local preview](../docs/preview.sh) together. Verify the local package is available to Documenter in CI. Keep the existing GitHub Pages base path and deployment policy. No deployment is part of this plan.

## Delivery and review

- **Reading order.** Keep the two frame guides and RWA example together. Recheck sign and frequency conventions in the SW examples whenever the frame definitions change.
- **Each phase.** Run all changed examples in isolated sessions. Compare the results with the relevant tests, review the rendered pages and link each guide to the calculation it supports. Keep the site build independent of private demos and saved notebook output.
- **Coverage review.** Give every supported operation a searchable home in a guide or a Core article. Compare the exports, declaration syntax and overloaded Julia functions with the articles. Record where each feature is taught and exercised, or the reason it is deferred. A reference to a name in prose alone does not demonstrate the operation.
- **Maintenance.** Include documentation and a runnable check when a public feature settles. Keep the notebook inventory current and update the guide scope in [implementation](implementation.md) and [handoff](HANDOFF.md) as each phase lands.

### Acceptance checks

- Review each article from the perspective of a first-time reader. Can they explain the question, follow one calculation by hand, interpret the output and predict what changes when one input varies? If a step requires guessing a convention or looking up an unexplained symbol, revise it before publication.
- The site title returns to the homepage. The header contains Start, Usage Guide, Core and Examples in order. Start opens the first page of the Usage Guide. Each section has a usable sidebar and mobile route. No live guide leads to a raw notebook or a planning document to finish an explanation.
- Search finds the relevant article for `@algebra`, `operator_matrix`, `adjoint`, “charge cutoff”, `frame_transform`, `rwa`, `schrieffer_wolff`, “SW” and `numerical`. Previous and next stay within the selected section. Historical pages are clearly identified.
- Every article runs independently. Verify exact results when available and state tolerances and validity limits for numerical studies. Test at least one hat, dagger, tensor label, matrix, map diagram and linked figure in the built HTML.
- Build from a clean checkout at both `/` and `/SymbolicQuantumTheory/`. Check links, assets, aliases, old anchors and the archive. Confirm the preview command and the Pages build use the same source.
