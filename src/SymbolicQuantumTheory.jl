module SymbolicQuantumTheory
using UUIDs
using LinearAlgebra: tr
import LinearAlgebra
import LinearAlgebra: tr
import Latexify
import LaTeXStrings
import Symbolics
import Symbolics: simplify, terms
import SymbolicUtils
import TermInterface as TI
export QuantumTheory, AlgebraicState, state_value, lattice_theory, site_model, lattice_operator,
       FiberTransport, transport, pullback, transport_connection, ObservableRegion,
       RegionInclusion, LocalityDeclaration, declare_locality, SmearedField, smear, field_strategy,
       PolynomialRing, PolynomialElement, polynomial, ring_generators, RingMap, AffineChart,
       CoordinateMap, FreeModule, ModuleElement, ModuleMap, base_change, restrict_scalars, scalar_action
export ChartDomain, SmoothChart, ChartWitness, SmoothTransition,
       jacobian, inverse_jacobian, metric_pullback, density_pullback
export configuration_model, ChartSectionModel, chart_sections, LocalSection, ChartRewrite,
       CoordinateRewrite, differential_operators, coordinate_derivative, coordinate_position, cartesian_momentum, laplace_beltrami,
       chart_integral, chart_integral_parts, OscillatorBridge
export matrix_unit
export ExchangePolicy, fock_model, occupation_basis, fock_ket, fock_annihilation, fock_creation,
       fock_number, fock_parity, operator_parity, fock_embed, fock_swap,
       fock_lift, fock_generator_lift, fock_factorization, phase_braid
export finite_hilbert_model, occurrence, tensor_model, direct_sum_model, tensor_unit_model,
       ordinary_tensor_context, support_model, finite_map, finite_matrix, inclusion,
       projection, swapmap, associator, left_unitor, right_unitor, dual_model,
       evaluation, coevaluation, embed, sector_model, sector_inclusion, sector_projector,
       fiberwise_tensor, external_tensor
export MapContext, MapObject, MorphismSignature, morphism, ismorphism,
       domain, codomain, mapcontext, compose, identitymap, zeromap, tensor, tensorunit,
       AlgebraPresentation, AlgebraRelation, with_relations, algebra_generators,
       RelationRewrite, TrustedRewrite, RewriteStrategy, MatrixRepresentation,
       AlgebraHomomorphism, represent
export AbstractBase, BaseMap, BundleMap, FiberModel, BaseMeasure, GeometryCondition,
       base_dimension, base_points, point_status, apply_map, apply_fiber, measure_on,
       fiber_rank, geometry_conditions, AnalyticStructure, StateSpaceModel,
       section_model, hilbert_sections, abstract_hilbert_model, point_hilbert_model,
       configuration_line_model, SpaceRepresentation, space_model, space_representation,
       geometric_origin, state_dimension, SectionData, section, point_value,
       section_innerproduct, multiplication_operator, kernel_operator, section_operator_matrix,
       OperatorRepresentation
export Algebra, pauli_algebra, boson_algebra, angular_momentum_algebra, canonical_algebra, oscillator_algebra, configuration_algebra,
       ContinuousSpace, HilbertSpace, TensorSpace, SectionSpace, FockSpace, SectorSpace,
       PointBase, DiscreteBase, ContinuousBase, Bundle, fiber, Signature, QAtomic, QExpr, QuantumDisplay,
       operator, ket, bra, density, signature, isket, isbra, isoperator, isscalar, scope,
       IDENTITY, identityoperator, zerooperator, operators, modeoperators, QAlgebraRules, extended_algebra,
       simplify, constructor_rules, simplify_rules

export StateNotation, EigenFamily, EigenFamilyTemplate, @eigenfamily, eigenfamily, eigenfamilies,
       hbar, normalization, normalization_convention,
       UnitNorm, UnspecifiedNorm, DeltaNormalized, overlap, collapse_scalars, complete_basis,
       fock_state, position_state, momentum_state, coherent_state
export @algebra, @product_rules, @commutation_rules, @anticommutation_rules,
       ProductRules, CommutationRules, AnticommutationRules,
       generators, adjoints, product_rules, commutation_rules, anticommutation_rules,
       derived_operators, family_names, parameters
export Index, indexvalue, CountingMeasure, ContinuousMeasure, delta, DiracDelta, KroneckerDelta,
       bound_sum, bound_integral, expand_finite
export partialtrace, assumptions, tr, ishermitian, expectation, substitute, set_zero,
       rewrite, to_ladder, to_quadrature, RewriteTransformation, GeneratorRewrite
export power_series, SeriesContext, series_rule, series_coefficients, series_depends
export differentiate, frame_transform, HarmonicSolver, solve_time_generator
export occupation_function, occupation_diagonal, OccupationSolver, OccupationDenominator
export expand, commutator, anticommutator, nested_commutator, radical_rules
export find, terms, coefficient, @pattern, var"@..."
export Transition, TransitionSolver, TransitionDenominator, transition_blocks, retainedpart, eliminatedpart
export BlockDecomposition, diagonalpart, offdiagonalpart,
       EigenoperatorSolver, GeneratorSolution, solve_generator, SWResult,
       schrieffer_wolff, transform

# Algebra declarations precede spaces; the rewrite engine needs QExpr.
include("algebra/rules.jl")
include("algebra/types.jl")
include("structure/types.jl")
include("geometry/bases.jl")
include("geometry/measures.jl")
include("geometry/bundles.jl")
include("geometry/bundle_products.jl")
include("geometry/models.jl")
include("spaces/spaces.jl")
include("spaces/models.jl")
include("spaces/model_adapters.jl")
include("spaces/exchange_guards.jl")
include("qexpression/qexpression.jl")
include("structure/structure.jl")
include("algebra/algebra.jl")
include("indices/indices.jl")
include("functions/functions.jl")
include("states/states.jl")
include("algebra/macro.jl")
include("families/families.jl")
include("operations/operations.jl")
include("geometry/smooth/smooth.jl")
include("representations/representations.jl")
include("series/series.jl")
include("calculus/calculus.jl")
include("representations/finite/series_dependency.jl")
include("perturbation/perturbation.jl")
include("perturbation/blocks/finite_adapter.jl")
include("operations/occupation/finite_adapter.jl")
include("geometry/affine/affine.jl")
include("theories/records.jl")
include("theories/locality.jl")
# Scalar LaTeX hooks require the operation function heads defined above.
include("qexpression/scalar_display.jl")
include("qexpression/latex.jl")
end
