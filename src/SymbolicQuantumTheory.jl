module SymbolicQuantumTheory
using UUIDs
using LinearAlgebra: tr
import LinearAlgebra
import LinearAlgebra: tr
import Latexify
import LaTeXStrings
import Symbolics
import SymbolicUtils
import TermInterface as TI
export QuantumTheory, AlgebraicState, state_value, lattice_theory, site_model, lattice_operator,
       FiberTransport, transport, pullback, transport_connection, ObservableRegion,
       RegionInclusion, LocalityDeclaration, declare_locality, SmearedField, smear, field_strategy,
       PolynomialRing, PolynomialElement, polynomial, ring_generators, RingMap, AffineChart,
       CoordinateMap, FreeModule, ModuleElement, ModuleMap, base_change, restrict_scalars, scalar_action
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
export Algebra, pauli_algebra, boson_algebra, angular_momentum_algebra, canonical_algebra,
       ContinuousSpace, HilbertSpace, TensorSpace, SectionSpace, FockSpace, SectorSpace,
       PointBase, DiscreteBase, ContinuousBase, Bundle, fiber, Signature, QAtomic, QExpr, QuantumDisplay,
       operator, ket, bra, density, signature, isket, isbra, isoperator, isscalar, scope,
       IDENTITY, identityoperator, zerooperator, operators, modeoperators, QAlgebraRules, extended_algebra,
       simplify, constructor_rules, simplify_rules

export StateNotation, EigenFamily, eigenfamily, hbar, normalization, normalization_convention,
       UnitNorm, UnspecifiedNorm, DeltaNormalized, overlap,
       fock_state, position_state, momentum_state, coherent_state
export Index, indexvalue, CountingMeasure, ContinuousMeasure, delta,
       bound_sum, bound_integral, expand_finite
export partialtrace, assumptions, tr, ishermitian, expectation, substitute,
       to_ladder, to_quadrature
export power_series, SeriesContext, series_rule, series_coefficients, series_depends
export differentiate, frame_transform, HarmonicSolver, solve_time_generator
export occupation_function, occupation_diagonal, OccupationSolver, OccupationDenominator
export normalform, commutator, anticommutator, nested_commutator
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
include("geometry/models.jl")
include("spaces/spaces.jl")
include("spaces/models.jl")
include("spaces/fock_models.jl")
include("qexpression/qexpression.jl")
include("structure/structure.jl")
include("algebra/algebra.jl")
include("indices/indices.jl")
include("states/states.jl")
include("operations/operations.jl")
include("geometry/sections.jl")
include("geometry/representations.jl")
include("structure/finite_maps.jl")
include("structure/fock_maps.jl")
include("series/series.jl")
include("perturbation/perturbation.jl")
include("structure/calculus.jl")
include("theories/records.jl")
include("theories/locality.jl")
include("theories/polynomial_modules.jl")
# Scalar LaTeX hooks require the operation function heads defined above.
include("qexpression/scalar_display.jl")
include("qexpression/latex.jl")
end
