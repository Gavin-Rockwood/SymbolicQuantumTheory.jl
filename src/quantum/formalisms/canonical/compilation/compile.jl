struct CompiledScalarCoefficient{F,P}
    evaluate::F
    positions::P
end

struct CompiledMatrixOperation{F,A}
    operation::F
    arguments::A
end

struct MatrixCompilationPlan{P,K,S,D,I,E}
    parameters::P
    keys::K
    spaces::S
    dimensions::D
    inputs::I
    expression::E
end

const CompilationLiteral = Union{Number,AbstractMatrix}

evaluate_compilation(value::CompilationLiteral, values) = value

function checked_compilation_scalar(value)
    value isa Number && is_concrete_scalar(value) && isfinite(value) ||
        throw(ArgumentError("compiled scalar coefficients must evaluate to finite numbers"))
    return value
end

evaluate_compilation(coefficient::CompiledScalarCoefficient, values) =
    checked_compilation_scalar(coefficient.evaluate(map(index -> values[index], coefficient.positions)...))

function evaluate_compilation(node::CompiledMatrixOperation, values)
    result = node.operation(map(child -> evaluate_compilation(child, values), node.arguments)...)
    return result isa Number ? checked_compilation_scalar(result) : result
end

function evaluate_matrix_plan(plan::MatrixCompilationPlan, values::Tuple)
    length(values) == length(plan.parameters) ||
        throw(ArgumentError("expected $(length(plan.parameters)) positional parameter values"))
    all(value -> value isa Real && is_concrete_scalar(value) && isfinite(value), values) ||
        throw(ArgumentError("parameter values must be finite concrete real numbers"))
    return Matrix(evaluate_compilation(plan.expression, values))
end

(plan::MatrixCompilationPlan)(values...) = evaluate_matrix_plan(plan, values)

function (plan::MatrixCompilationPlan)(values::AbstractDict)
    return evaluate_matrix_plan(plan, runtime_variables(plan.inputs, values))
end

function (plan::MatrixCompilationPlan)(values::AbstractDict, time::Real)
    compilation_is_static(plan.expression) && return Matrix(evaluate_compilation(plan.expression, ()))
    return evaluate_matrix_plan(plan, runtime_variables(plan.inputs, values, time))
end

function (plan::MatrixCompilationPlan)(::Nothing, time::Real)
    compilation_is_static(plan.expression) || throw(ArgumentError("the compiled plan requires parameter values"))
    return Matrix(evaluate_compilation(plan.expression, ()))
end

compilation_parameter(value) = value isa Symbolics.Num && SymbolicUtils.issym(Symbolics.value(value)) &&
    Symbolics.symtype(Symbolics.value(value)) <: Real
compilation_parameter_name(value) = Symbolics.getname(Symbolics.value(value))

compilation_scalar_syntax(value) = false
compilation_scalar_syntax(value::Real) = isfinite(value)
compilation_scalar_syntax(value::Complex) =
    compilation_scalar_syntax(real(value)) && compilation_scalar_syntax(imag(value))
compilation_scalar_syntax(value::Symbolics.Num) = compilation_scalar_syntax(scalar_raw(value))

function compilation_scalar_syntax(value::SymbolicUtils.BasicSymbolic)
    raw = scalar_raw(value)
    raw === value || return compilation_scalar_syntax(raw)
    SymbolicUtils.issym(raw) && return Symbolics.symtype(raw) <: Real
    SymbolicUtils.iscall(raw) || return false
    operation = SymbolicUtils.operation(raw)
    operation in ((+), (-), (*), (/), (^), sqrt, sin, cos, tan, exp, real, imag, conj) || return false
    return all(compilation_scalar_syntax, SymbolicUtils.arguments(raw))
end

function compilation_variables!(variables, expr)
    if expr.method === identity
        value = only(expr.arguments)
        if value isa Number
            compilation_scalar_syntax(value) ||
                throw(ArgumentError("unsupported scalar expression in matrix compilation"))
            collect_free_indices!(variables, value, true)
        elseif value isa CanonicalLeaf
            isempty(collect_free_indices!(Set{Symbolics.Num}(), value, true)) ||
                throw(ArgumentError("substitute symbolic operator labels before compiling"))
        end
    else
        for operand in expr.arguments
            operand isa CanonicalExpr || throw(ArgumentError("unsupported expression in matrix compilation"))
            compilation_variables!(variables, operand)
        end
    end
    return variables
end

function lower_compilation_scalar(expr, context)
    if expr.method === identity
        value = only(expr.arguments)
        value isa Number || throw(ArgumentError("unsupported scalar coefficient in matrix compilation"))
        coefficient = substitute_compilation_coefficient(value, context.inputs.fixed)
        factor, residual = split_compilation_scalar(coefficient)
        (residual === nothing || iszero(factor)) && return factor
        evaluator = compile_scalar_coefficient(residual, context)
        return isone(factor) ? evaluator : compilation_call(*, (factor, evaluator))
    end
    method = expr.method === adjoint ? conj : expr.method
    method in ((+), (-), (*), (^), conj) ||
        throw(ArgumentError("unsupported scalar coefficient in matrix compilation"))
    return compilation_call(method, map(term -> lower_compilation_scalar(term, context), expr.arguments))
end

function compile_scalar_coefficient(value, context)
    return get!(context.coefficients, value) do
        if numerically_closed(value)
            return checked_compilation_scalar(fold_numerical_scalar(value))
        end
        variables = collect_free_indices!(Set{Symbolics.Num}(), value, true)
        positions = Tuple(index for (index, parameter) in pairs(context.inputs.parameters) if parameter in variables)
        length(positions) == length(variables) || throw(ArgumentError("missing a scalar parameter in matrix compilation"))
        parameters = map(index -> context.inputs.parameters[index], positions)
        # Distinct symbolic identities can share a printed name. Use fresh names
        # so that the generated Julia function always has distinct arguments.
        arguments = map(parameter -> Symbolics.variable(gensym(compilation_parameter_name(parameter))), parameters)
        renamed = substitute_compilation_coefficient(value, Dict(zip(parameters, arguments)); fold=Val(false))
        evaluator = Symbolics.build_function(renamed, arguments...; expression=Val(false))
        return CompiledScalarCoefficient(evaluator, positions)
    end
end

function compilation_call(operation, arguments::Tuple)
    if all(arg -> arg isa CompilationLiteral, arguments)
        result = operation(arguments...)
        return result isa Number ? checked_compilation_scalar(result) : result
    end
    return CompiledMatrixOperation(operation, arguments)
end

function compilation_sum(terms)
    static = nothing
    dynamic = Any[]
    for term in terms
        if term isa CompilationLiteral
            static = static === nothing ? term : static + term
        else
            push!(dynamic, term)
        end
    end
    static === nothing || pushfirst!(dynamic, static)
    length(dynamic) == 1 && return only(dynamic)
    return compilation_call(+, Tuple(dynamic))
end

function compilation_product(factors...)
    return foldl(*, factors)
end

function compilation_product_runs(factors)
    static = nothing
    runs = Any[]
    for factor in factors
        if factor isa CompilationLiteral
            static = static === nothing ? factor : compilation_call(*, (static, factor))
        else
            static === nothing || push!(runs, static)
            static = nothing
            push!(runs, factor)
        end
    end
    static === nothing || push!(runs, static)
    length(runs) == 1 && return only(runs)
    return compilation_call(compilation_product, Tuple(runs))
end

function lookup_compilation_matrix(expr, layout)
    matrix = get(layout.operators, expr, nothing)
    matrix === nothing || return matrix
    partner = adjoint(expr)
    matrix = get(layout.operators, partner, nothing)
    return matrix === nothing ? nothing : adjoint(matrix)
end

function compilation_local_products(factors, context)
    layout = context.layout
    groups = joint_word_groups(factors)
    groups === nothing && return factors
    resolved = Dict{Int,AbstractMatrix}()
    consumed = BitSet()
    for group in groups.words
        length(group) > 1 || continue
        word = joint_word(factors, group)
        compilation_word_kind(word) === nothing && continue
        matrix = lookup_compilation_matrix(word, layout)
        matrix === nothing && continue
        resolved[first(group)] = matrix
        union!(consumed, Iterators.drop(group, 1))
    end
    return Tuple(haskey(resolved, i) ? resolved[i] : factor for (i, factor) in pairs(factors) if !(i in consumed))
end

function lower_compilation_product(expr, context)
    parameters = filter(term -> isempty(canonical_expression_systems(term)), expr.arguments)
    operators = filter(term -> !isempty(canonical_expression_systems(term)), expr.arguments)
    operator_factors = compilation_local_products(operators, context)
    factors = map(term -> term isa CanonicalExpr ? lower_compilation(term, context) : term, operator_factors)
    if !isempty(parameters)
        scalars = map(term -> lower_compilation_scalar(term, context), parameters)
        factors = (compilation_product_runs(scalars), factors...)
    end
    return compilation_product_runs(factors)
end

function lower_compilation(expr, context)
    method = expr.method
    if isempty(canonical_expression_systems(expr))
        return lower_compilation_scalar(expr, context)
    end
    layout = context.layout
    if length(canonical_expression_systems(expr)) == 1 && compilation_word_kind(expr) !== nothing
        matrix = lookup_compilation_matrix(expr, layout)
        matrix === nothing || return matrix
    end
    if method === identity
        value = only(expr.arguments)
        compilation_is_identity(expr) && return layout.unit
        value isa CanonicalLeaf && value.method === zero && return zero(layout.unit)
        throw(ArgumentError("no matrix binding for operator $expr"))
    elseif method === (*)
        return lower_compilation_product(expr, context)
    elseif method === (+)
        return compilation_sum(map(term -> lower_compilation(term, context), expr.arguments))
    elseif method === (^)
        base, exponent = expr.arguments
        quantum_literal_scalar(exponent) ||
            throw(ArgumentError("matrix compilation requires a nonnegative integer operator power"))
        degree = scalar_raw(only(exponent.arguments))
        degree isa Integer && !(degree isa Bool) && degree >= 0 ||
            throw(ArgumentError("matrix compilation requires a nonnegative integer operator power"))
        return compilation_call(^, (lower_compilation(base, context), degree))
    elseif method in ((-), adjoint, exp, sin, cos)
        return compilation_call(method, (lower_compilation(only(expr.arguments), context),))
    end
    throw(ArgumentError("unsupported operator operation in matrix compilation"))
end

"""
    compile(expr::CanonicalExpr, spaces, operators; parameters=nothing,
            free_parameters=nothing, auto_time_dependence=true, scalar=1,
            energy_shift=0, herm_check=0)

Compile a canonical expression to a callable numerical matrix plan. `spaces`
sets tensor order, with its first space varying slowest. `operators` maps
local operators and complete scalar-free local words to square matrices.
For products on independent spaces, use an exact supplied complete local
word before falling back to its separate factors. Preserve the order of
factors on each space. The plan snapshots the matrices and returns a fresh
matrix on each call.

Call the plan with finite real values in `plan.parameters` order, or pass a
dictionary keyed by `plan.keys`. Passing `parameters` as a dictionary fixes
unselected inputs at their reference values. Select runtime inputs with
`free_parameters` by Symbolics identity or unambiguous full name.
`plan(p, t)` evaluates selected time functions at `t` when
`auto_time_dependence=true`, or reads their numerical values when false.
`plan(p)` always reads numerical values. The plan also exposes `plan.spaces`
and `plan.dimensions` in tensor order. A plan with no free inputs takes no
arguments. Positional calls retain the selected schema even if a coefficient
vanishes at construction.

Return `scalar * (result - energy_shift * I)` in the supplied units.
For a fixed-matrix term decomposition, `herm_check > 0` symmetrizes each
final scaled matrix whose Hermiticity defect has trace norm below the
threshold. Use [`compiled_terms`](@ref) to obtain those matrices and their
scalar callbacks.

Supports scalar coefficients, ordered sums and products, adjoints, and matrix
`exp`, `sin`, and `cos`. Substitute operator labels and evaluate held expressions
before compiling. Matrix powers require nonnegative integer exponents.
Scalar coefficient arithmetic uses Julia's numerical functions and must
produce finite values. Explicit domain conditions and guards must be discharged
before compilation.
"""
function compile(expr::CanonicalExpr, spaces, operators::AbstractDict; parameters=nothing,
                 free_parameters=nothing, auto_time_dependence=true, scalar=1,
                 energy_shift=0, herm_check=0)
    contains_held_binding(expr) && throw(ArgumentError("evaluate held expressions before compiling"))
    relations = Relations()
    quantum_role(expr, relations) === :operator ||
        throw(ArgumentError("matrix compilation requires an operator endomorphism"))
    isempty(joint_domain_conditions(expr, relations)) ||
        throw(ArgumentError("resolve expression domain conditions before compiling"))
    checked_compilation_scalar(scalar)
    checked_compilation_scalar(energy_shift)
    herm_check isa Real && is_concrete_scalar(herm_check) && isfinite(herm_check) && herm_check >= 0 ||
        throw(ArgumentError("herm_check must be a finite nonnegative real threshold"))
    inputs = compilation_inputs(expr, parameters, free_parameters, auto_time_dependence)
    layout = compilation_layout(expr, spaces, operators)
    context = (; layout, inputs, coefficients=Dict{Number,Any}())
    expression = lower_compilation(expr, context)
    result = finish_compilation(expression, layout.unit, scalar, energy_shift, herm_check)
    return MatrixCompilationPlan(inputs.parameters, inputs.keys, layout.spaces, layout.dimensions, inputs, result)
end
