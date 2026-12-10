import Symbolics
using Test, SymbolicQuantumTheory, TermInterface
using Symbolics: @variables, Num
using SymbolicUtils: @rule
import SymbolicQuantumTheory: simplify, substitute

include("spaces/signatures.jl")
include("qexpression/arithmetic.jl")
include("algebra/rules.jl")
include("algebra/builtins.jl")
include("algebra/declarations.jl")
include("algebra/normal_forms.jl")
include("states/overlaps.jl")
include("states/angular_momentum.jl")
include("states/canonical.jl")
include("states/construction.jl")
include("indices/accumulation.jl")
include("operations/traces_and_functions.jl")
include("operations/representations.jl")
include("operations/assumptions.jl")
include("operations/commutators.jl")

include("qexpression/display.jl")

include("states/notation.jl")

include("qexpression/composite_display.jl")

include("series/power_series.jl")

include("perturbation/schrieffer_wolff.jl")

include("operations/occupation_functions.jl")
include("perturbation/occupation_solver.jl")

include("operations/multimode_occupations.jl")
include("perturbation/multimode_solver.jl")
include("perturbation/time_dependent.jl")

include("operations/mixed_transitions.jl")
include("perturbation/transitions.jl")

include("series/perturbative_similarity.jl")

include("structure/morphisms.jl")
include("structure/presentations.jl")
include("structure/representations.jl")

include("structure/geometry.jl")

include("structure/composites.jl")

include("structure/fock.jl")

include("structure/calculus.jl")

include("structure/theories.jl")
