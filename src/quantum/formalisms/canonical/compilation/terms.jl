substitute_compilation_coefficient(value, replacements; fold=Val(true)) = value

function substitute_compilation_coefficient(value::Symbolics.Num, replacements; fold=Val(true))
    return isempty(replacements) ? value : Symbolics.substitute(value, replacements; fold)
end

function substitute_compilation_coefficient(value::Complex, replacements; fold=Val(true))
    return complex(substitute_compilation_coefficient(real(value), replacements; fold),
                   substitute_compilation_coefficient(imag(value), replacements; fold))
end

function split_compilation_complex(a, b, original)
    afactor, arest = split_compilation_scalar(a)
    bfactor, brest = split_compilation_scalar(b)
    isequal(arest, brest) && return complex(afactor, bfactor), arest
    arest === nothing && iszero(afactor) && return im * bfactor, brest
    brest === nothing && iszero(bfactor) && return afactor, arest
    return 1, original
end

function compilation_denominator_factor(factor, denominator)
    iszero(denominator) && throw(ArgumentError("a fixed scalar coefficient has a zero denominator"))
    if denominator isa Union{Integer,Rational} && exact_basis_scalar(factor)
        return checked_compilation_scalar(basis_coordinate(basis_widen(factor) * (1 // basis_widen(denominator))))
    end
    return checked_compilation_scalar(factor / denominator)
end

function split_compilation_scalar(value)
    if numerically_closed(value)
        return checked_compilation_scalar(fold_numerical_scalar(value)), nothing
    end
    value isa Complex && return split_compilation_complex(real(value), imag(value), value)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return 1, value
    operation = SymbolicUtils.operation(raw)
    arguments = map(Symbolics.wrap, SymbolicUtils.arguments(raw))
    if operation === (*)
        factor, residual = 1, nothing
        for argument in arguments
            fixed, dynamic = split_compilation_scalar(argument)
            factor = checked_compilation_scalar(factor * fixed)
            dynamic === nothing && continue
            residual = residual === nothing ? dynamic : residual * dynamic
        end
        return factor, residual
    elseif operation === (/) && length(arguments) == 2 && numerically_closed(last(arguments))
        factor, residual = split_compilation_scalar(first(arguments))
        denominator = checked_compilation_scalar(fold_numerical_scalar(last(arguments)))
        return compilation_denominator_factor(factor, denominator), residual
    elseif operation === (-) && length(arguments) == 1
        factor, residual = split_compilation_scalar(only(arguments))
        return -factor, residual
    end
    return 1, value
end

add_compilation_offset(a, b) = checked_compilation_scalar(contraction_arithmetic(+, a, b))

function compilation_term_factor(a, b)
    isone(a) && return b
    isone(b) && return a
    return checked_compilation_scalar(contraction_arithmetic(*, a, b))
end

function split_compilation_offset(value)
    if numerically_closed(value)
        return checked_compilation_scalar(fold_numerical_scalar(value)), nothing
    elseif value isa Complex
        real_offset, real_residual = split_compilation_offset(real(value))
        imag_offset, imag_residual = split_compilation_offset(imag(value))
        residual = complex(something(real_residual, 0), something(imag_residual, 0))
        return complex(real_offset, imag_offset), residual
    end
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return 0, value
    operation = SymbolicUtils.operation(raw)
    operation in ((+), (-)) || return 0, value
    arguments = SymbolicUtils.arguments(raw)
    offset, residual = 0, nothing
    for (index, argument) in pairs(arguments)
        fixed, dynamic = split_compilation_offset(Symbolics.wrap(argument))
        if operation === (-) && (length(arguments) == 1 || index > 1)
            fixed = compilation_term_factor(-1, fixed)
            dynamic === nothing || (dynamic = -dynamic)
        end
        offset = add_compilation_offset(offset, fixed)
        dynamic === nothing || (residual = residual === nothing ? dynamic : residual + dynamic)
    end
    return offset, residual
end

function lower_residual_scalar_coefficient(value, context)
    offset, residual = split_compilation_offset(value)
    residual === nothing && return offset
    factor, dynamic = split_compilation_scalar(residual)
    (dynamic === nothing || iszero(factor)) && return add_compilation_offset(offset, factor)
    evaluator = compile_scalar_coefficient(dynamic, context)
    remainder = isone(factor) ? evaluator : compilation_call(*, (factor, evaluator))
    return iszero(offset) ? remainder : compilation_call(+, (offset, remainder))
end

struct AffineCompilation{M,T}
    constant::M
    terms::T
end

compilation_is_static(expression) = expression isa AbstractMatrix
compilation_is_static(expression::AffineCompilation) = isempty(expression.terms)

lowered_scalar(value) = value isa Union{Number,CompiledScalarCoefficient}
lowered_scalar(value::CompiledMatrixOperation) = all(lowered_scalar, value.arguments)

function split_lowered_coefficient(value)
    value isa Number && return value, nothing
    if value isa CompiledMatrixOperation && value.operation in ((*), compilation_product)
        factor, residuals = 1, Any[]
        for argument in value.arguments
            fixed, residual = split_lowered_coefficient(argument)
            factor = checked_compilation_scalar(factor * fixed)
            residual === nothing || push!(residuals, residual)
        end
        return factor, isempty(residuals) ? nothing : compilation_product_runs(residuals)
    elseif value isa CompiledMatrixOperation && value.operation in ((-), conj) && length(value.arguments) == 1
        factor, residual = split_lowered_coefficient(only(value.arguments))
        operation = value.operation
        return operation(factor), residual === nothing ? nothing : compilation_call(operation, (residual,))
    end
    return 1, value
end

function split_lowered_offset(value)
    value isa Number && return value, nothing
    value isa CompiledMatrixOperation || return 0, value
    (; operation, arguments) = value
    if operation === (+)
        offset, residuals = 0, Any[]
        for argument in arguments
            fixed, residual = split_lowered_offset(argument)
            offset = add_compilation_offset(offset, fixed)
            residual === nothing || push!(residuals, residual)
        end
        residual = isempty(residuals) ? nothing : compilation_sum(residuals)
        return offset, residual
    elseif operation in ((-), conj) && length(arguments) == 1
        offset, residual = split_lowered_offset(only(arguments))
        dynamic = residual === nothing ? nothing : compilation_call(operation, (residual,))
        fixed = operation === (-) ? compilation_term_factor(-1, offset) : conj(offset)
        return fixed, dynamic
    end
    return 0, value
end

function collect_affine_compilation!(terms, expression, negative=false, conjugate=false)
    if expression isa AbstractMatrix
        matrix = conjugate ? compilation_adjoint(expression) : expression
        push!(terms, (negative ? -matrix : matrix, nothing))
        return true
    end
    expression isa CompiledMatrixOperation || return false
    (; operation, arguments) = expression
    if operation === (+)
        return all(term -> collect_affine_compilation!(terms, term, negative, conjugate), arguments)
    elseif operation === (-)
        return collect_affine_compilation!(terms, only(arguments), !negative, conjugate)
    elseif operation === adjoint || operation === compilation_adjoint
        return collect_affine_compilation!(terms, only(arguments), negative, !conjugate)
    elseif operation in ((*), compilation_product)
        matrices = filter(term -> term isa AbstractMatrix, arguments)
        coefficients = filter(lowered_scalar, arguments)
        !isempty(matrices) && length(matrices) + length(coefficients) == length(arguments) || return false
        matrix = compilation_product(matrices...)
        factor, residual = isempty(coefficients) ? (1, nothing) :
            split_lowered_coefficient(compilation_product_runs(coefficients))
        offset, residual = residual === nothing ? (1, nothing) : split_lowered_offset(residual)
        dynamic_factor = 1
        if residual !== nothing
            dynamic_factor, residual = split_lowered_coefficient(residual)
            residual === nothing && (offset = add_compilation_offset(offset, dynamic_factor))
        end
        if conjugate
            matrix, factor, offset = compilation_adjoint(matrix), conj(factor), conj(offset)
            dynamic_factor = conj(dynamic_factor)
            residual = residual === nothing ? nothing : compilation_call(conj, (residual,))
        end
        negative && (factor = compilation_term_factor(-1, factor))
        if !iszero(offset)
            fixed_factor = compilation_term_factor(factor, offset)
            push!(terms, (isone(fixed_factor) ? matrix : fixed_factor * matrix, nothing))
        end
        if residual !== nothing
            scaled_factor = compilation_term_factor(factor, dynamic_factor)
            dynamic_matrix = isone(scaled_factor) ? matrix : scaled_factor * matrix
            push!(terms, (dynamic_matrix, residual))
        end
        return true
    end
    return false
end

function compilation_hermiticity(matrix, threshold)
    iszero(threshold) && return matrix
    LinearAlgebra.ishermitian(matrix) && return matrix
    defect = matrix - adjoint(matrix)
    return compilation_trace_norm_below(defect, threshold) ? (matrix + compilation_adjoint(matrix)) / 2 : matrix
end

compilation_trace_norm_below(defect, threshold) = sum(LinearAlgebra.svdvals(defect)) < threshold

function compilation_trace_norm_below(defect::SparseArrays.SparseMatrixCSC, threshold)
    values = SparseArrays.nonzeros(defect)
    LinearAlgebra.norm(values) >= threshold && return false
    sum(abs, values) < threshold && return true
    rows, columns, _ = SparseArrays.findnz(defect)
    nonzero = findall(!iszero, values)
    support_rows = sort!(unique!(rows[nonzero]))
    support_columns = sort!(unique!(columns[nonzero]))
    return compilation_trace_norm_below(Matrix(defect[support_rows, support_columns]), threshold)
end

function finish_compilation(expression, unit, scalar, shift, threshold)
    iszero(scalar) && return AffineCompilation(scalar * zero(unit), ())
    terms = Tuple{AbstractMatrix,Any}[]
    if !collect_affine_compilation!(terms, expression)
        iszero(threshold) || throw(ArgumentError("herm_check requires a fixed-matrix term decomposition"))
        shifted = iszero(shift) ? expression : compilation_call(+, (expression, -shift * unit))
        return isone(scalar) ? shifted : compilation_call(*, (scalar, shifted))
    end
    constant = compilation_shifted_zero(unit, shift)
    dynamic = Tuple{AbstractMatrix,Any}[]
    for (matrix, coefficient) in terms
        if coefficient === nothing
            constant += matrix
        elseif !iszero(matrix)
            scaled = compilation_hermiticity(scalar * matrix, threshold)
            iszero(scaled) || push!(dynamic, (scaled, coefficient))
        end
    end
    return AffineCompilation(compilation_hermiticity(scalar * constant, threshold), Tuple(dynamic))
end

compilation_shifted_zero(unit, shift) = -shift * unit

function compilation_shifted_zero(unit::SparseArrays.SparseMatrixCSC, shift)
    iszero(shift) || return -shift * unit
    return SparseArrays.spzeros(Base.promote_op(*, typeof(shift), eltype(unit)), size(unit)...)
end

compilation_positions!(positions, value) = positions
compilation_positions!(positions, value::CompiledScalarCoefficient) = union!(positions, value.positions)

function compilation_positions!(positions, value::CompiledMatrixOperation)
    for child in value.arguments
        compilation_positions!(positions, child)
    end
    return positions
end

function compiled_term_callback(coefficient, inputs)
    positions = Tuple(compilation_positions!(BitSet(), coefficient))
    return (parameters, time) -> evaluate_compilation(coefficient, runtime_variables(inputs, parameters, time, positions))
end

snapshot_compiled_term(matrix) = deepcopy(Matrix(matrix))
snapshot_compiled_term(matrix::Union{Matrix,SparseArrays.SparseMatrixCSC}) = deepcopy(matrix)

compiled_term_eltype(backend, constant, terms) = nothing

snapshot_compiled_term(matrix, ::Nothing) = snapshot_compiled_term(matrix)

function snapshot_compiled_term(matrix, ::Type{T}) where {T}
    eltype(matrix) === T && return snapshot_compiled_term(matrix)
    converted = Matrix{T}(matrix)
    return isbitstype(T) ? converted : deepcopy(converted)
end

function snapshot_compiled_term(matrix::SparseArrays.SparseMatrixCSC, ::Type{T}) where {T}
    eltype(matrix) === T && return snapshot_compiled_term(matrix)
    values = Vector{T}(undef, length(matrix.nzval))
    for (index, value) in pairs(matrix.nzval)
        converted = convert(T, value)
        values[index] = isbitstype(T) ? converted : deepcopy(converted)
    end
    return SparseArrays.SparseMatrixCSC(size(matrix)..., copy(matrix.colptr), copy(matrix.rowval), values)
end

"""
    compiled_terms(plan)

Return `(; constant, terms)` for a compile plan with a fixed-matrix term
decomposition. Each `(matrix, coefficient)` contributes `coefficient(p, t) * matrix`
in addition to `constant`. A callback reads only the runtime keys used by its
coefficient. The matrices are copies and can be modified independently of the
plan. Nonseparable operations such as parameter-dependent matrix exponentials
remain callable as plans. For distributed products, supply complete matrix
words for the resulting operator terms when projection changes a product.
For a time-dependent QuantumToolbox plan, the exported matrices share a
complex floating-point element type so `QobjEvo` can accept fractional and
complex coefficients. Static plans and ordinary matrix exports preserve
their original element types.
Plans with runtime scalar integrals must be evaluated as a whole so their
terms can share each interval's solve.
"""
function compiled_terms(plan::MatrixCompilationPlan)
    isempty(plan.integrals) ||
        throw(ArgumentError("Call the whole compiled plan to share runtime scalar integrals across terms"))
    expression = plan.expression
    expression isa AffineCompilation ||
        throw(ArgumentError("the compiled plan has no fixed-matrix term decomposition"))
    type = compiled_term_eltype(plan.backend, expression.constant, expression.terms)
    constant = compilation_wrap(plan.backend, snapshot_compiled_term(expression.constant, type))
    terms = map(expression.terms) do (matrix, coefficient)
        return compilation_wrap(plan.backend, snapshot_compiled_term(matrix, type)),
               compiled_term_callback(coefficient, plan.inputs)
    end
    return (; constant, terms)
end
