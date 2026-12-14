# Pre-1.0 compatibility notes

This is a development checkpoint, not a new package version. The module name,
package UUID, public function names, and exported bindings are preserved across
the reorganization. The new user-facing capability is custom operator basis
targets declared on `Algebra`.

- `rewrite(expr; basis=:name)` accepts a declared custom basis. An unknown
  custom target is rejected. In a mixed expression, converted generators are
  replaced once and unsupported families remain untouched. Historical `:ladder`
  and `:quadrature` requests, and their convenience wrappers, remain valid.
- The preceding scalar-expression change is still in force. Quantum contractions
  and traces retain their structure. Code that needs a native scalar explicitly
  calls `collapse_scalars`. Completeness still requires an explicit matching
  declaration. No changes to physics or scalar evaluation rules are part of this
  reorganization.
- Basis rewriting, local `simplify`, and polynomial `expand` are distinct
  operations. There is no `normalform` compatibility alias. Explicit finite
  realizations, fixed-fiber checks, context/endpoint validation, and Fock parity
  safeguards still apply.
- Source paths and private helper names changed. Call public functions rather
  than including implementation files directly. Generic calculus no longer
  depends on SW helpers. Matrix and section realizations, Fock representations,
  affine geometry, and the specialized solvers have separate source owners.

## Saved expressions

Source examples and notebooks are the supported way to recreate expressions.
Julia serialization of internal AST cells, callbacks, scoped contexts or
generated identifiers is not a stable interchange format across package
versions. An `Algebra` now stores basis-target capabilities; old serialized
instances should be reconstructed from their public declarations. The
reorganization does not introduce a new serialization format, migrate saved
expressions, or promise preservation of random identities across sessions.

## Verification and performance

See [migration progress](migration_progress.md) for the audited test and notebook
counts. Run [the phase-9 benchmark](benchmarks/phase9.jl) with
`julia --project=. docs/development/benchmarks/phase9.jl`. It reports package-load
time and allocations, then median warm time and allocations for each operation.
See the [matched comparison](benchmarks/phase9_results.md) for results and limitations.
