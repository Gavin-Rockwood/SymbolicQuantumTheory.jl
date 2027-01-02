module SymbolicQuantumTheory

export AbstractSpace, Space, AbstractStructure, NoStructure, Property
export hasstructure, structure, hasprop, belongs, satisfies
export Point, AbstractFunctionSpace, MapSpace, Maps, Signature, AbstractMap, Map
export domain, codomain, identitymap, factors, evaluate, Injective, Membership
export Assumption, Equation, RewriteRule, Relations, extend, rewrite_once, substitute
export ConditionStatus, Established, Contradicted, Unresolved, Not
export condition_status, domain_requirements, domain_conditions
export guarded_divide, ScalarQuotient, Nonzero, symbolic_rewrite_once
export ×, ProductSpace, productspace, productpoint, projection, pairing, simplify_projection
export tensor, ⊗, indexed_tensor, tensor_factors, tensor_map, tensor_unit_map, embed, tensor_rules
export pullback, pullback_pair, pullback_point, concrete_map, concrete_point, EqualTo
export Lattice, sites, bonds
export LatticeGeometry, LatticeLink, links, displacement, bond_length
export LatticePath, link_index, compose_paths, winding
export LatticeComplex, plaquettes, boundary_matrix
export GroupStructure, VectorSpaceStructure, FieldStructure, AlgebraStructure, HomSpace
export RealField, ComplexField, VectorSpace, scalar_field, Linear, islinear, Hom, End
export addition, scalar_multiplication, multiplication, additive_inverse, AbelianGroup
export coefficients, collect_coefficients, collect_like_coefficients, numerical
export find, terms, coefficient, wildcard, match_pattern, var"@..."
export operator_factors, operator_properties, is_identity_operator, is_adjoint_factor, qidentity
export Algebra, ParametricRule, simplify, action, @algebra
export InnerProductStructure, InnerProductSpace, inner_product, induced_norm, induced_metric
export Hilbert, FiniteDimensional, Complete, Bounded, BoundedHom, BoundedHomSpace, isbounded, bound
export Nonnegative
export algebraic_dual, continuous_dual, riesz, inverse_riesz, precomposition
export DenseIn, dense_domain, expand_adjoint, simplify_operator
export Isometry, Coisometry, SelfAdjoint, Idempotent, Unitary, OrthogonalProjection, Positive
export is_unitary, is_hermitian
export QuantumFormalism, CanonicalQuantumMechanics, QExpr, equation
export FermionModes, BosonModes, multiparticle, BraidOperators, FusionSector
export hopping_hamiltonian, bond_current, peierls_probe
export longitudinal_conductivity
export hopping_loop_product, hopping_flux_phase
export CSSCode, logical_qubits, syndrome
export FusionTreeSector, fusion_recoupling, OrderedFusionSector, fusion_exchange
export sector, occupation_labels, particle_number, particle_change
export QAlgebra, HilbertSpace, observable, commutator, HalfIntegers, ℤ, ℕ₀, ℂ
export expand, factor_left, factor_right, anticommutator, power_series, set_zero, keep_only
export order_operators
export @procedure, ProcedureHistory, parameterize
export procedure_tree, procedure_bindings, save_procedure, load_procedure
export schrieffer_wolff, SchriefferWolffResult, dressing
export perturbation, PerturbationResult
export transform, frame_transform, lie_transform
export commutator_closure, CommutatorClosureResult
export rotating_frame, interaction_picture, rwa
export rename_index, resolution, delta, free_indices, IndexMembership
export integral, index_range
export factor_integrals, evaluate_integrals
export propagator, magnus, dyson, fer, commutator_free, floquet_magnus, van_vleck
export propagate
export Kets, Bras, Operators, ket, bra, operator, basis_vector, Normalized
export StateFamily, EigenFamily, eigenket, eigenvalue, with_family
export with_overlaps, basis_change, change_basis, overlap_matrix
export operator_matrix, Spec, tr, ptrace, density, density_conditions
export to_numeric, prepare_numeric, NumericalEvaluator, compiled_terms, evaluate!
export purity, entropy, spectral_function
export interpret, generate_map, quantum_role, ket_vector
export diagram, tikz, structure_diagram, mermaid
export measurement, expectation, squared_norm, unit_phase, UnitModulus, AtMost

include("core/core.jl")
include("display/display.jl")
include("quantum/interface.jl")
include("quantum/expressions/qexpr.jl")
include("quantum/algebras/algebras.jl")
include("quantum/algebras/display.jl")
include("quantum/algorithms/algorithms.jl")
include("quantum/formalisms/canonical/canonical.jl")
include("quantum/qec/css.jl")
include("quantum/procedures/procedures.jl")

# Keep the package's default declaration vocabulary at the assembly boundary.
default_quantum_algebra(::Type{QAlgebra}) =
    (CanonicalQuantumMechanics, canonical_algebra_section)

end
