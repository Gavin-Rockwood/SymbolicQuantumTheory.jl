module SymbolicQuantumTheory

import LinearAlgebra: ×

export AbstractSpace, Space, AbstractStructure, NoStructure, Property
export hasstructure, structure, hasprop, belongs, satisfies
export Point, AbstractFunctionSpace, MapSpace, Maps, Signature, AbstractMap, Map
export domain, codomain, identitymap, factors, evaluate, Injective, Membership
export Assumption, Equation, RewriteRule, Relations, extend, rewrite_once, substitute
export ConditionStatus, Established, Contradicted, Unresolved, Not
export condition_status, domain_requirements, domain_conditions
export guarded_divide, ScalarQuotient, Nonzero, symbolic_rewrite_once
export ×, ProductSpace, productspace, productpoint, projection, pairing, simplify_projection
export pullback, pullback_pair, pullback_point, concrete_map, concrete_point, EqualTo
export GroupStructure, VectorSpaceStructure, FieldStructure, AlgebraStructure, HomSpace
export RealField, ComplexField, VectorSpace, scalar_field, Linear, islinear, Hom, End
export addition, scalar_multiplication, multiplication, additive_inverse, AbelianGroup
export collect_coefficients
export Algebra, ParametricRule, simplify, action, @algebra
export InnerProductStructure, InnerProductSpace, inner_product, induced_norm, induced_metric
export Hilbert, FiniteDimensional, Complete, Bounded, BoundedHom, BoundedHomSpace, isbounded, bound
export Nonnegative
export algebraic_dual, continuous_dual, riesz, inverse_riesz, precomposition
export DenseIn, dense_domain, expand_adjoint, simplify_operator
export Isometry, Coisometry, SelfAdjoint, Idempotent, Unitary, OrthogonalProjection, Positive
export QuantumFormalism, CanonicalQuantumMechanics, QExpr
export QAlgebra, HilbertSpace, observable, commutator, HalfIntegers
export Kets, Bras, Operators, ket, bra, operator, basis_vector, Normalized
export interpret, interpret_map, quantum_role, ket_vector
export measurement, expectation, squared_norm, unit_phase, UnitModulus, AtMost

include("core/interface.jl")
include("core/properties.jl")
include("core/structures.jl")
include("core/spaces.jl")
include("core/points.jl")
include("core/maps/function_spaces.jl")
include("core/maps/signatures.jl")
include("core/maps/maps.jl")
include("core/membership.jl")
include("core/maps/evaluation.jl")
include("core/maps/composition_properties.jl")
include("core/maps/composition.jl")
include("core/relations.jl")
include("core/domains.jl")
include("core/rewriting.jl")
include("core/symbolic/scalars.jl")
include("core/symbolic/terminterface.jl")
include("core/symbolic/rules.jl")
include("core/constructions/products.jl")
include("core/constructions/pullbacks.jl")
include("core/algebra/structures.jl")
include("core/algebra/vector_spaces.jl")
include("core/algebra/hom.jl")
include("core/algebra/operations.jl")
include("core/algebra/algebras.jl")
include("core/algebra/actions.jl")
include("core/algebra/inner_products.jl")
include("core/algebra/hilbert_spaces.jl")
include("core/algebra/bounded_maps.jl")
include("core/algebra/operator_properties.jl")
include("core/algebra/duals.jl")
include("core/algebra/adjoints.jl")
include("quantum/formalisms.jl")
include("quantum/qexpr.jl")
include("quantum/canonical/spaces.jl")
include("quantum/canonical/adjoints.jl")
include("quantum/canonical/products.jl")
include("quantum/algebras.jl")
include("quantum/simplification.jl")
include("quantum/families.jl")
include("quantum/display.jl")
include("quantum/canonical/measurements.jl")

end
