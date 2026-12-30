module SymbolicQuantumTheoryQuantumToolboxExt

import QuantumToolbox as QT
import SparseArrays
import SymbolicQuantumTheory as SQT

function operator_space(value::QT.QuantumObject)
    QT.isoper(value) && value.data isa AbstractMatrix ||
        throw(ArgumentError("a QuantumToolbox operator is required"))
    size(value.data, 1) == size(value.data, 2) && value.dimensions.to == value.dimensions.from ||
        throw(DimensionMismatch("a QuantumToolbox operator must have matching input and output dimensions"))
    return value.dimensions.to
end

SQT.compilation_binding_data(value::QT.QuantumObject) = (value.data, operator_space(value))

function SQT.compilation_backend(::QT.AbstractSpace, spaces, dimensions)
    native_spaces = map(spaces, dimensions) do space, dimension
        space === nothing ? QT.Space(dimension) : space
    end
    return QT.Dimensions(foldl(kron, native_spaces))
end

SQT.compilation_wrap(dimensions::QT.Dimensions, matrix) =
    QT.QuantumObject(matrix; type=QT.Operator(), dims=dimensions)

stored_entries(matrix) = matrix
stored_entries(matrix::SparseArrays.SparseMatrixCSC) = SparseArrays.nonzeros(matrix)

function native_term_eltype(matrix)
    type = eltype(matrix)
    isconcretetype(type) && return type
    return mapreduce(typeof, promote_type, stored_entries(matrix); init=Union{})
end

function SQT.compiled_term_eltype(::QT.Dimensions, constant, terms)
    isempty(terms) && return nothing
    type = foldl(terms; init=native_term_eltype(constant)) do current, (matrix, _)
        return promote_type(current, native_term_eltype(matrix))
    end
    # QobjEvo uses each operator's element type to store its callback value.
    return complex(float(type))
end

# Give compiled-term callbacks their symbolic time key without changing the
# caller's parameter dictionary or copying it at every evaluation.
struct EvolutionParameters{P,K,T,W} <: AbstractDict{Any,Any}
    parameters::P
    time_key::K
    time::T
    waveform_time::W
end

Base.haskey(values::EvolutionParameters, key) =
    (values.time_key !== nothing && isequal(key, values.time_key)) || haskey(values.parameters, key)

function Base.getindex(values::EvolutionParameters{P,K,T}, key) where {P,K,T}
    values.time_key !== nothing && isequal(key, values.time_key) && return values.time
    parameter = values.parameters[key]
    if !(parameter isa Number) && applicable(parameter, values.waveform_time)
        parameter = parameter(values.waveform_time)
    end
    return convert(T, SQT.checked_runtime_value(parameter, key))
end

Base.length(values::EvolutionParameters) =
    length(values.parameters) + (values.time_key !== nothing && !haskey(values.parameters, values.time_key))

function evolution_pairs(values::EvolutionParameters)
    keys = (first(pair) for pair in values.parameters
            if values.time_key === nothing || !isequal(first(pair), values.time_key))
    ordered = values.time_key === nothing ? keys : Iterators.flatten(((values.time_key,), keys))
    return (key => values[key] for key in ordered)
end

Base.iterate(values::EvolutionParameters, state...) = iterate(evolution_pairs(values), state...)

const EMPTY_EVOLUTION_PARAMETERS = Base.ImmutableDict{Any,Any}()

function evolution_coefficient(coefficient, time_key, ::Type{T}) where {T}
    return function (parameters, time)
        values = parameters isa Union{Nothing,QT.NullParameters} ? EMPTY_EVOLUTION_PARAMETERS : parameters
        values isa AbstractDict ||
            throw(ArgumentError("QuantumToolbox runtime parameters must be supplied as a dictionary"))
        current_time = convert(T, SQT.checked_runtime_value(time, :time))
        inputs = EvolutionParameters(values, time_key, current_time, time)
        return coefficient(inputs, current_time)
    end
end

function SQT.numeric_operator_evolution(plan::SQT.MatrixCompilationPlan, time)
    plan.expression isa SQT.AffineCompilation && isempty(plan.integrals) ||
        throw(ArgumentError("QuantumToolbox evolution needs fixed operator matrices with scalar callbacks. Supply numeric parameter values to obtain a static operator."))
    (; constant, terms) = SQT.compiled_terms(plan)
    if plan.backend === nothing
        dimensions = QT.Dimensions(plan.dimensions)
        entry_type = SQT.compiled_term_eltype(dimensions, constant, terms)
        constant = SQT.compilation_wrap(dimensions, SQT.snapshot_compiled_term(constant, entry_type))
        terms = map(terms) do (matrix, coefficient)
            operator = SQT.compilation_wrap(dimensions, SQT.snapshot_compiled_term(matrix, entry_type))
            return operator, coefficient
        end
    end
    callbacks = map(terms) do (operator, coefficient)
        T = typeof(real(zero(eltype(operator.data))))
        return operator, evolution_coefficient(coefficient, time, T)
    end
    isempty(callbacks) && return QT.QobjEvo(constant)
    return QT.QobjEvo((constant, callbacks...))
end

function SQT.evaluate!(destination::QT.QuantumObject, plan::SQT.MatrixCompilationPlan, args...)
    operator_space(destination)
    dimensions = plan.backend === nothing ? QT.Dimensions(plan.dimensions) : plan.backend
    destination.dimensions == dimensions ||
        throw(DimensionMismatch("destination QuantumToolbox dimensions must match the compiled layout"))
    SQT.evaluate!(destination.data, plan, args...)
    return destination
end

function SQT.numeric_ket_binding_data(value::QT.QuantumObject)
    QT.isket(value) && value.data isa AbstractVector ||
        throw(ArgumentError("a QuantumToolbox ket is required"))
    return value.data, value.dimensions.to
end

SQT.numeric_ket_subspaces(space::QT.TensorSpace) = space.spaces
SQT.numeric_ket_space_dimension(space::QT.AbstractSpace) = QT.get_size(space)
SQT.numeric_ket_wrap(backend::QT.Dimensions, vector, dimensions) =
    QT.QuantumObject(vector; type=QT.Ket(), dims=backend.to)

end
