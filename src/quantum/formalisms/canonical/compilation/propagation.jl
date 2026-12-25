import StaticArrays

struct PreparedPropagationCompilation{P}
    plan::P
    exponentials::Int
end

struct PreparedSmallDensePropagation{P,C}
    plan::P
    exponentials::C
end

const SmallDensePropagationReal = Union{Float32,Float64,Int32,Int64,Rational{Int32},Rational{Int64}}
const SmallDensePropagationScalar = Union{SmallDensePropagationReal,ComplexF32,ComplexF64,
                                         Complex{Int32},Complex{Int64}}

small_dense_evaluation(value, dimension) = nothing
small_dense_evaluation(value::SmallDensePropagationScalar, dimension) = value
small_dense_evaluation(value::CompiledScalarCoefficient, dimension) = value

function small_dense_evaluation(matrix::Matrix{T}, ::Val{N}) where {T<:SmallDensePropagationScalar,N}
    size(matrix) == (N, N) || return nothing
    return StaticArrays.SMatrix{N,N,T}(matrix)
end

function small_dense_evaluation(node::CompiledMatrixOperation, dimension)
    operation = node.operation
    operation in ((+), (-), (*), (^), adjoint, conj, compilation_adjoint, compilation_product, exp) ||
        return nothing
    arguments = map(child -> small_dense_evaluation(child, dimension), node.arguments)
    any(isnothing, arguments) && return nothing
    return CompiledMatrixOperation(operation === exp ? small_dense_exponential : operation, arguments)
end

function small_dense_evaluation(expression::CompiledEntrySum, dimension)
    constant = small_dense_evaluation(expression.constant, dimension)
    constant === nothing && return nothing
    matrices = map(matrix -> small_dense_evaluation(matrix, dimension), expression.matrices)
    any(isnothing, matrices) && return nothing
    return CompiledEntrySum(constant, matrices, expression.coefficients)
end

function evaluate_compilation(expression::CompiledEntrySum{<:StaticArrays.SMatrix{N,N}}, values) where {N}
    weights = compilation_weights(expression, values)
    entries = ntuple(Val(N * N)) do index
        row, column = (index - 1) % N + 1, (index - 1) ÷ N + 1
        return compilation_entry(expression.constant[row, column], expression.matrices, weights, row, column)
    end
    return StaticArrays.SMatrix{N,N}(entries)
end

small_dense_exponential(value) = exp(value)

function small_dense_exponential(matrix::StaticArrays.SMatrix{N,N,T}) where {N,T}
    # Keep large entries and unusual precision on the regular dense path.
    if !(T <: Union{Float32,Float64,ComplexF32,ComplexF64}) || !(maximum(abs, matrix) <= 1)
        return StaticArrays.SMatrix{N,N}(exp(Matrix(matrix)))
    end
    if N == 2
        # Use the general Padé method on a block diagonal extension. The
        # specialized 2×2 methods can divide a difference by a tiny gap.
        z = zero(T)
        padded = StaticArrays.SMatrix{3,3}((matrix[1,1], matrix[2,1], z,
                                           matrix[1,2], matrix[2,2], z, z, z, z))
        gate = exp(padded)
        return StaticArrays.SMatrix{2,2}((gate[1,1], gate[2,1], gate[1,2], gate[2,2]))
    end
    return exp(matrix)
end

compilation_exponential_count(expression) = 0

function compilation_exponential_count(node::CompiledMatrixOperation)
    # Static exponentials were folded when the plan was constructed.
    count = Int(node.operation === exp)
    for argument in node.arguments
        count += compilation_exponential_count(argument)
    end
    return count
end

function prepare_propagation_evaluation(evaluation, dimensions, storage)
    storage === :dense || return nothing
    dimension = prod(dimensions)
    1 <= dimension <= 4 || return nothing
    return small_dense_evaluation(evaluation, Val(dimension))
end

function propagation_prepare(plan::MatrixCompilationPlan, diagnostics::Bool)
    evaluation = plan.propagation_evaluation
    if evaluation !== nothing
        exponentials = diagnostics ? compilation_exponential_count(plan.evaluation) : missing
        return PreparedSmallDensePropagation(plan, exponentials)
    end
    diagnostics || return plan
    return PreparedPropagationCompilation(plan, compilation_exponential_count(plan.evaluation))
end

propagation_finish(plan::MatrixCompilationPlan, matrix) = compilation_wrap(plan.backend, matrix)
propagation_finish(step::PreparedPropagationCompilation, matrix) = propagation_finish(step.plan, matrix)
propagation_finish(step::PreparedSmallDensePropagation, matrix) = propagation_finish(step.plan, Matrix(matrix))

propagation_integral_work(::Nothing) = (0, 0)
propagation_integral_work(work::ScalarIntegralWork) = (work.solves, work.steps)

function propagation_compilation_sample(plan, left, right, args, exponentials)
    values = compilation_call_values(plan, (left, right, args...))
    if left == right
        gate = compilation_identity_matrix(prod(plan.dimensions), plan.storage)
        return (; gate, exponentials=0, scalar_solves=0, solver_steps=0)
    end

    work = ismissing(exponentials) || isempty(plan.integrals) ? nothing : ScalarIntegralWork(0, 0)
    values = compilation_integral_values(plan.integrals, values, work)
    gate = allocate_compilation_result(plan.evaluation, values)
    scalar_solves, solver_steps = propagation_integral_work(work)
    return (; gate, exponentials, scalar_solves, solver_steps)
end

function propagation_sample(plan::MatrixCompilationPlan, left, right, args::Tuple, diagnostics::Bool)
    exponentials = diagnostics ? compilation_exponential_count(plan.evaluation) : missing
    return propagation_compilation_sample(plan, left, right, args, exponentials)
end

function propagation_sample(step::PreparedPropagationCompilation, left, right, args::Tuple, ::Bool)
    return propagation_compilation_sample(step.plan, left, right, args, step.exponentials)
end

function propagation_sample(step::PreparedSmallDensePropagation, left, right, args::Tuple, ::Bool)
    return propagation_compilation_sample(step.plan, left, right, args, step.exponentials)
end

function propagation_zero_sample(step::PreparedSmallDensePropagation, left, right, args::Tuple, ::Bool)
    return propagation_compilation_sample(step.plan, left, right, args, step.exponentials)
end

function propagation_sample(step::PreparedSmallDensePropagation, left::SmallDensePropagationReal,
                            right::SmallDensePropagationReal, args::Tuple{Vararg{SmallDensePropagationReal}}, ::Bool)
    plan = step.plan
    values = compilation_call_values(plan, (left, right, args...))
    work = ismissing(step.exponentials) || isempty(plan.integrals) ? nothing : ScalarIntegralWork(0, 0)
    values = compilation_integral_values(plan.integrals, values, work)
    gate = evaluate_compilation(plan.propagation_evaluation, values)
    scalar_solves, solver_steps = propagation_integral_work(work)
    return (; gate, exponentials=step.exponentials, scalar_solves, solver_steps)
end
