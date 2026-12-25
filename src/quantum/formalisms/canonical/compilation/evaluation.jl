function compilation_call_values(plan::MatrixCompilationPlan, values::Tuple)
    length(values) == length(plan.parameters) ||
        throw(ArgumentError("expected $(length(plan.parameters)) positional parameter values"))
    all(compilation_real_value, values) ||
        throw(ArgumentError("parameter values must be finite concrete real numbers"))
    return values
end

compilation_call_values(plan::MatrixCompilationPlan, args::Tuple{AbstractDict}) =
    runtime_variables(plan.inputs, only(args))

function compilation_call_values(plan::MatrixCompilationPlan, args::Tuple{AbstractDict,Real})
    static_compilation_call(plan) && return ()
    return runtime_variables(plan.inputs, args...)
end

function compilation_call_values(plan::MatrixCompilationPlan, args::Tuple{Nothing,Real})
    static_compilation_call(plan) || throw(ArgumentError("the compiled plan requires parameter values"))
    return ()
end

static_compilation_call(plan) = isempty(plan.integrals) && compilation_is_static(plan.expression)

@inline function (plan::MatrixCompilationPlan)(args::Vararg{Any,N}) where {N}
    values = compilation_integral_values(plan.integrals, compilation_call_values(plan, args))
    return compilation_wrap(plan.backend, allocate_compilation_result(plan.evaluation, values))
end

function allocate_compilation_result(expression, values)
    return copy_compilation_matrix(evaluate_compilation(expression, values))
end

copy_compilation_matrix(matrix) = Matrix(matrix)
copy_compilation_matrix(matrix::SparseArrays.SparseMatrixCSC) = copy(matrix)

struct CompiledEntrySum{M,A,C}
    constant::M
    matrices::A
    coefficients::C
end

prepare_compilation_evaluation(expression) = expression

function prepare_compilation_evaluation(expression::AffineCompilation)
    entries = CompiledEntrySum(expression.constant, map(first, expression.terms), map(last, expression.terms))
    return prepare_compilation_entries(entries)
end

prepare_compilation_entries(entries::CompiledEntrySum) = entries

@inline function compilation_weights(expression::CompiledEntrySum, values)
    coefficients = expression.coefficients
    length(coefficients) <= 32 && return map(coefficient -> evaluate_compilation(coefficient, values), coefficients)
    return long_compilation_weights(coefficients, values)
end

# Keep each callable's concrete type visible past Base's long tuple map fallback.
@generated function long_compilation_weights(coefficients::T, values) where {T<:Tuple}
    return Expr(:tuple, (:(evaluate_compilation(getfield(coefficients, $index), values))
                         for index in 1:fieldcount(T))...)
end

@inline compilation_entry(value, ::Tuple{}, ::Tuple{}, i, j) = value

@inline function compilation_entry(value, matrices::NTuple{N,M}, weights::NTuple{N,W}, i, j) where {N,M,W}
    @inbounds for k in 1:N
        value = value + weights[k] * matrices[k][i, j]
    end
    return value
end

@inline function compilation_entry(value, matrices, weights, i, j)
    matrix = first(matrices)
    @inbounds updated = value + first(weights) * matrix[i, j]
    return compilation_entry(updated, Base.tail(matrices), Base.tail(weights), i, j)
end

function overwrite_compilation!(destination, constant, matrices, weights)
    @inbounds for (j, column) in enumerate(axes(destination, 2)), (i, row) in enumerate(axes(destination, 1))
        value = compilation_entry(constant[i, j], matrices, weights, i, j)
        destination[row, column] = value
    end
    return destination
end

@inline compilation_result_type(type, ::Tuple{}, ::Tuple{}) = type

@inline function compilation_result_type(type, matrices::NTuple{N,M}, weights::NTuple{N,W}) where {N,M,W}
    product = Base.promote_op(*, W, eltype(M))
    for _ in 1:N
        result = Base.promote_op(+, type, product)
        result === type && return type
        type = result
    end
    return type
end

@inline function compilation_result_type(type, matrices, weights)
    product = Base.promote_op(*, typeof(first(weights)), eltype(first(matrices)))
    result = Base.promote_op(+, type, product)
    return compilation_result_type(result, Base.tail(matrices), Base.tail(weights))
end

function allocate_compilation_result(expression::CompiledEntrySum, values)
    weights = compilation_weights(expression, values)
    result_type = compilation_result_type(eltype(expression.constant), expression.matrices, weights)
    destination = Matrix{result_type}(undef, size(expression.constant))
    return overwrite_compilation!(destination, expression.constant, expression.matrices, weights)
end

compilation_aliases(destination, expression) = false
compilation_aliases(destination, matrix::AbstractMatrix) = Base.mightalias(destination, matrix)

compilation_aliases(destination, expression::CompiledMatrixOperation) =
    any(child -> compilation_aliases(destination, child), expression.arguments)

function compilation_aliases(destination, expression::CompiledEntrySum)
    compilation_aliases(destination, expression.constant) && return true
    for matrix in expression.matrices
        compilation_aliases(destination, matrix) && return true
    end
    return false
end

function write_compilation_result!(destination, expression, values)
    result = evaluate_compilation(expression, values)
    size(result) == size(destination) || throw(DimensionMismatch("computed matrix does not match destination"))
    return overwrite_compilation!(destination, result, (), ())
end

function write_compilation_result!(destination, expression::CompiledEntrySum, values)
    weights = compilation_weights(expression, values)
    return overwrite_compilation!(destination, expression.constant, expression.matrices, weights)
end

"""
    evaluate!(destination::AbstractMatrix, plan::MatrixCompilationPlan, args...)

Evaluate a [`compile`](@ref) plan with the same inputs as `plan(args...)`,
overwrite `destination`, and return it. The destination must be writable, have
the compiled square matrix's size, and share no storage with the plan's matrices.
Each completed entry is converted to the destination element type.

Plans with a fixed-matrix term decomposition write their result directly to the
destination. Sparse destinations for sparse plans use the union of all their
term patterns. Entries outside that pattern are removed, and positions within
it are retained even when their values vanish. Other plans, such as
parameter-dependent matrix exponentials,
compute the intermediate matrix operations before copying their result.
"""
@inline function evaluate!(destination::AbstractMatrix, plan::MatrixCompilationPlan, args::Vararg{Any,N}) where {N}
    dimension = prod(plan.dimensions)
    size(destination) == (dimension, dimension) ||
        throw(DimensionMismatch("destination must have size ($dimension, $dimension)"))
    compilation_aliases(destination, plan.evaluation) &&
        throw(ArgumentError("destination cannot alias the compiled plan's matrices"))
    values = compilation_integral_values(plan.integrals, compilation_call_values(plan, args))
    return write_compilation_result!(destination, plan.evaluation, values)
end

include("sparse_evaluation.jl")
