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

function SQT.evaluate!(destination::QT.QuantumObject, plan::SQT.MatrixCompilationPlan, args...)
    operator_space(destination)
    dimensions = plan.backend === nothing ? QT.Dimensions(plan.dimensions) : plan.backend
    destination.dimensions == dimensions ||
        throw(DimensionMismatch("destination QuantumToolbox dimensions must match the compiled layout"))
    SQT.evaluate!(destination.data, plan, args...)
    return destination
end

end
