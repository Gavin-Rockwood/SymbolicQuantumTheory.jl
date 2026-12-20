# Regression tests

Run `julia --project=. test/runtests.jl` from the project root.
The runner supplies imports and explicitly includes every test file. Feature test
files are designed to run through that runner.

Folders mirror source ownership: `algebra/`, `spaces/`, `qexpression/`, `states/`,
`indices/`, and `operations/`. State-construction regressions cover fresh versus
structural identity, normalization, wrapper equivalence, family validation, and
substitution. Existing cross-feature regressions remain grouped by their primary
responsibility.

Register additional test files in `runtests.jl`. Prefer meaningful mathematical
and API invariants over tests that merely restate implementation details.
