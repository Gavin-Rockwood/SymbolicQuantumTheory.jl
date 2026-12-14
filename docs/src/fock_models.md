# Finite Fock models and exchange

This phase-6 checkpoint implements finite occupation realizations with explicit
statistics, map lifts, parity-safe embeddings and a small phase-braid example.
The [progress checklist](../development/migration_progress.md) records remaining
migration work. These are typed `QExpr` maps on `StateSpaceModel` objects, not a
second expression hierarchy.

## Occupation models

```julia
ctx = MapContext(:modes; linear=true, dagger=true, monoidal=true, symmetric=true)
H = finite_hilbert_model(:two_modes, 2; context=ctx)
F = fock_model(H; statistics=:fermion)
B = fock_model(H; statistics=:boson, cutoff=2)
occupation_basis(F) # ((0,0), (0,1), (1,0), (1,1))
c1 = fock_annihilation(F, 1)
c2 = fock_annihilation(F, 2)
finite_matrix(anticommutator(c1, c2'), F)
fock_ket(F, (1,1))
```

`ExchangePolicy(:boson)` and `ExchangePolicy(:fermion)` are the supported policies.
Unknown statistics fail. The one-particle model must have an executable finite
complex orthonormal realization, not just a dimension declaration.

Fermions use all exterior powers, with occupations 0 or 1 per mode. Bosons require
an explicit **total-particle** cutoff, so two modes with cutoff 2 have dimension 6,
not 9. The basis is lexicographic with the last mode changing fastest. Default
`max_dimension=1024` bounds occupation enumeration and also bounds the mode count;
callers can explicitly raise it. Models/maps record all-vector finite domains.
No infinite/unbounded Fock lift is inferred from a finite mode declaration.

`fock_annihilation`, `fock_creation`, `fock_number`, `fock_parity` and `fock_ket`
provide occupation maps and vectors. Fermionic annihilation includes the sign
`(-1)^(sum of occupations in earlier modes)`. Bosonic amplitudes contain square
roots and generally use floating arithmetic. CAR is exact in the finite fermionic
representation. Bosonic CCR holds only away from the total-cutoff boundary;
finite matrices never assert the full infinite-dimensional identity.

Expressions retain ordered symbolic words. `finite_matrix` verifies CAR and other
representation-specific identities; those identities are not globally installed as
symbolic rewrite rules. General symbolic graded normal ordering remains deferred.

## Exchange and local operators

For a tensor of explicit Fock factors, use `fock_embed(local,product,position)`.
For fermions it verifies homogeneous parity and inserts the product of preceding
factor parities for an odd operator. Mixed-parity operators must be split into
homogeneous components first. Unknown numeric realizations or parity fail.
`fock_swap(left,right)` includes `(-1)^(Nleft*Nright)`; ordinary `swapmap` and
`embed` reject fermionic constructions. Mixed-statistics local embeddings are
currently unsupported.

Ordinary `tensor` accepts verified even fermionic maps and identities/zeros, but
rejects odd, mixed or unresolved fermionic maps. This prevents the ungraded tensor
interchange rule from erasing a required sign. Unknown abstract morphisms retain
Fock provenance in their endpoint object keys; dropping matrix metadata cannot
bypass this guard. Odd operations remain usable as ordered maps on a common Fock
object and through explicit `fock_embed` maps.

### Exchange-path audit

| Path | Contract |
| --- | --- |
| Typed tensor construction | Checks fermionic endpoint provenance and verified even parity |
| TermInterface and substitution | Rebuild through checked tensor construction |
| Typed normal forms/simplification | Preserve ordered common-support maps; tensor interchange only receives admissible tensors |
| Legacy products, disjoint-support sorting and state contractions | Fermionic expressions rejected at shared QExpr construction, before ordinary rules can act |
| Finite evaluation and partial trace | Explicit numeric realization and ordered factorization; no inferred graded trace |
| Swap/local embedding | Require explicit Fock exchange/parity maps for fermionic models |
| Lifts and unsupported domains | Require finite bases and compatible policies/cutoffs; reject unavailable realizations |

Legacy `FockSpace(h)` retains its formal bosonic meaning and existing syntax.
`space_model` exposes its declared completion and finite-particle-core domain;
it never invents a cutoff. A legacy `FockSpace(h;statistics=:fermion)` remains an
inspectable declaration with no default generators, but constructing ordinary
legacy quantum expressions on it now fails with guidance. Wrapping a finite
fermionic model in a legacy Hilbert adapter cannot bypass this boundary.
`fock_model(legacy_fock; cutoff=...)` explicitly converts a supported finite
one-particle realization. General legacy fermionic state/solver migration is still
phase-7 work.

## Functor and generator lifts

`fock_lift(A,source_fock,target_fock=source_fock)` implements Γ(A), preserving particle
number. It uses determinant blocks for fermions and normalized permanent blocks
for bosons, including rectangular one-particle maps. Bosonic source and target
must use the same total cutoff. The permanent implementation is exponential and
rejects sectors above 20 particles before computation; even below that bound it
is intended for small examples. Lift matrices use floating numeric arithmetic and
are tested with numerical tolerances where necessary.

`fock_generator_lift(A,F)` implements dΓ(A) as the sum of `A[i,j] aᵢ†aⱼ`; it requires
an endomorphism of the one-particle model. Tests check Γ composition/adjoints and
dΓ commutators against independent finite calculations. These do not supply
unbounded operator-domain proofs or a continuous-field second-quantization engine.

`fock_factorization(whole,left,right)` requires the whole one-particle model to be
the explicit ordered direct sum of the two factor models. For fermions this is a
finite equivalence between the Fock space and the ordered tensor, with local
operators represented using parity strings. For truncated bosons it is an
**isometry onto the total-cutoff subspace** of the factorwise tensor. It is not an
equivalence to that entire tensor, nor does unprojected creation intertwine at the
cutoff boundary. Infinite bosonic Fock/tensor equivalence remains formal/deferred.

## Non-symmetric braid example

`phase_braid(A,B; degrees_a, degrees_b, phase)` constructs an explicit finite map
with coefficient `phase^(degree_a*degree_b)` and exchanged factors. It requires a
monoidal context without imposed symmetry, known integer basis degrees, and a
concrete exactly unit-modulus phase. Tests with phase `im` check the braid relation
and show that exchanging twice is not the identity. Ordinary `swapmap` rejects
that context. This is a finite graded phase construction, not a general anyon
normalizer or a naturality claim for arbitrary non-degree-preserving maps.

See [the composites and Fock notebook](../../examples/composites_and_fock.ipynb) for an executable walkthrough.
