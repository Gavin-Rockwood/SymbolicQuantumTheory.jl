# Notebook examples

Select an IJulia kernel compatible with the repository manifest, such as
Julia 1.13.2, and run the cells in order. The first cell activates the
project from either the repository root or this directory. If dependencies
are missing, run
`julia --project=. -e 'using Pkg; Pkg.instantiate()'` from the repository root.

If IJulia is installed and Julia 1.13 has no registered kernel, run this
command with Julia 1.13.

```sh
julia -e 'using IJulia; IJulia.installkernel("Julia", "--project=@."; specname="julia-1.13")'
```

## Phase 1

- [Spaces and properties](spaces_and_properties.ipynb) compares named spaces and looks up parameterized declarations.
- [Structure selection](structure_selection.ipynb) combines independent structures, queries a parent kind, and selects a metric explicitly.

## Phase 2

- [Points and evaluation](points_and_evaluation.ipynb) evaluates a map at a point and evaluates a map returned by another map.
- [Map composition and signatures](map_composition_and_signatures.ipynb) compares composition groupings, checks injectivity, and declares a slot signature.

## Phase 3

- [Local equations and substitution](local_relations.ipynb) uses a left-inverse equation and carries injectivity through a substitution.
- [Guarded operations](guarded_operations.ipynb) checks pending membership in map evaluation and the nonzero condition for scalar cancellation.
- [SymbolicUtils rules on typed maps](symbolic_rules.ipynb) checks an idempotence premise and distinguishes same-name symbols during matching.

## Phase 4

- [Cartesian products and projections](cartesian_products.ipynb) groups inputs to a map, selects blocks, and applies a product of maps.
- [Compatible pairs and pullbacks](pullbacks.ipynb) compares concrete compatibility checks and resolves a symbolic compatibility equation.

## Phase 5

- [Vector spaces and field-aware linearity](vector_spaces.ipynb) constructs operation maps and checks which scalars pass through a real-linear map.
- [Linear map spaces and coefficients](linear_map_spaces.ipynb) evaluates a family of operators and collects coefficients of ordered map products.

## Phase 6

- [Inner products and completeness](inner_products.ipynb) checks scalar rules and completeness in a selected metric.
- [Bounded maps and adjoints](bounded_maps_and_adjoints.ipynb) checks a composite bound and compares an adjoint with its Riesz expansion.
- [Operator identities and local facts](operator_identities.ipynb) compares two-sided and one-sided cancellation and carries operator properties through local substitution.
- [Restricted adjoint domains](restricted_adjoints.ipynb) keeps unresolved membership visible and checks it with a local assumption.

## Phase 7

The first measurement in a fresh Julia kernel may take a few minutes to compile.

- [Kets, bras, and quantum products](canonical_roles.ipynb) follows a flat product through its roles and compares overlaps with outer products.
- [Symbolic measurement probabilities](symbolic_measurements.ipynb) follows a five-map measurement path and checks its relation to the projected norm.
- [A concrete qubit measurement](qubit_measurement.ipynb) uses exact rational amplitudes and checks the difference between a projection and half the identity.

## Algebra actions

- [Local rules for products and actions](algebra_actions.ipynb) checks a bundle section law and compares two raising maps on their own state spaces.
- [Spin-½ operator algebra](spin_half.ipynb) declares raising and lowering actions, a commutator, and a matrix element with quantum notation.
- [Angular momentum with structured kets](angular_momentum.ipynb) declares one indexed basis with `@algebra` and checks symbolic ladder actions, both endpoints, and an exact spin-3/2 transition.
