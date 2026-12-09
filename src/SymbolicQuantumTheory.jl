module SymbolicQuantumTheory
using UUIDs
using LinearAlgebra: tr
import LinearAlgebra: tr
import Latexify
import LaTeXStrings
import Symbolics
import SymbolicUtils
import TermInterface as TI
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
include("spaces/spaces.jl")
include("qexpression/qexpression.jl")
include("algebra/algebra.jl")
include("indices/indices.jl")
include("states/states.jl")
include("operations/operations.jl")
include("series/series.jl")
include("perturbation/perturbation.jl")
# Scalar LaTeX hooks require the operation function heads defined above.
include("qexpression/scalar_display.jl")
include("qexpression/latex.jl")
end
