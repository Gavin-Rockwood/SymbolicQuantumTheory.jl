struct CompiledScalarCoefficient{F,P}
    evaluate::F
    positions::P
end

struct CompiledMatrixOperation{F,A}
    operation::F
    arguments::A
end

struct MatrixCompilationPlan{P,K,S,D,I,E,V,B,G,Q}
    parameters::P
    keys::K
    spaces::S
    dimensions::D
    inputs::I
    expression::E
    evaluation::V
    storage::Symbol
    backend::B
    integrals::G
    propagation_evaluation::Q
end

function MatrixCompilationPlan(parameters, keys, spaces, dimensions, inputs, expression, storage, backend, integrals)
    evaluation = prepare_compilation_evaluation(expression)
    propagation_evaluation = prepare_propagation_evaluation(evaluation, dimensions, storage)
    return MatrixCompilationPlan(parameters, keys, spaces, dimensions, inputs, expression, evaluation,
                                 storage, backend, integrals, propagation_evaluation)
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
    arguments = node.arguments
    result = if node.operation === (+) && length(arguments) > 32
        evaluate_long_compilation_sum(arguments, values)
    else
        node.operation(map(child -> evaluate_compilation(child, values), arguments)...)
    end
    return result isa Number ? checked_compilation_scalar(result) : result
end

# A variadic matrix sum broadcasts over every term in one generated method.
# Evaluate large sums with a bounded argument count to limit compilation cost.
@noinline function evaluate_long_compilation_sum(arguments, values)
    @nospecialize arguments
    result = evaluate_compilation(first(arguments), values)
    for index in 2:length(arguments)
        result = result + evaluate_compilation(arguments[index], values)
    end
    return result
end

compilation_parameter(value) = value isa Symbolics.Num && SymbolicUtils.issym(Symbolics.value(value)) &&
    Symbolics.symtype(Symbolics.value(value)) <: Real
compilation_parameter_name(value) = Symbolics.getname(Symbolics.value(value))

compilation_scalar_syntax(value) = false
compilation_scalar_syntax(value::Real) = isfinite(value)
compilation_scalar_syntax(value::Complex) =
    compilation_scalar_syntax(real(value)) && compilation_scalar_syntax(imag(value))
compilation_scalar_syntax(value::Symbolics.Num) = compilation_scalar_syntax(scalar_raw(value))

compilation_scalar_operation(operation) =
    operation in ((+), (-), (*), (/), (^), mod, sqrt, sin, cos, sinpi, cospi, tan, exp, real, imag, conj)

function compilation_scalar_syntax(value::SymbolicUtils.BasicSymbolic)
    raw = scalar_raw(value)
    raw === value || return compilation_scalar_syntax(raw)
    SymbolicUtils.issym(raw) && return Symbolics.symtype(raw) <: Real
    SymbolicUtils.iscall(raw) || return false
    operation = SymbolicUtils.operation(raw)
    compilation_scalar_operation(operation) || return false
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
        return lower_compilation_literal(value, context)
    end
    method = expr.method === adjoint ? conj : expr.method
    method in ((+), (-), (*), (^), conj) ||
        throw(ArgumentError("unsupported scalar coefficient in matrix compilation"))
    return compilation_call(method, map(term -> lower_compilation_scalar(term, context), expr.arguments))
end

function lower_compilation_literal(value, context)
    coefficient = context.preserve_precision ?
                  typed_compilation_coefficient(value, context.inputs.fixed, context.precision) :
                  substitute_compilation_coefficient(value, context.inputs.fixed)
    factor, residual = split_compilation_scalar(coefficient)
    (residual === nothing || iszero(factor)) && return factor
    evaluator = lower_residual_scalar_coefficient(residual, context)
    return isone(factor) ? evaluator : compilation_call(*, (factor, evaluator))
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

lower_compilation_sum(terms, context) = compilation_sum(terms)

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
    return matrix === nothing ? nothing : compilation_adjoint(matrix)
end

compilation_adjoint(matrix) = adjoint(matrix)
compilation_adjoint(matrix::SparseArrays.SparseMatrixCSC) = copy(adjoint(matrix))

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
        identity_operator_atom(value) && return layout.unit
        value isa CanonicalLeaf && value.method === zero && return zero(layout.unit)
        throw(ArgumentError("no matrix binding for operator $expr"))
    elseif method === (*)
        return lower_compilation_product(expr, context)
    elseif method === (+)
        terms = map(expr.arguments) do term
            lowered = lower_compilation(term, context)
            return isempty(canonical_expression_systems(term)) ?
                   compilation_call(*, (lowered, layout.unit)) : lowered
        end
        return lower_compilation_sum(terms, context)
    elseif method === (^)
        base, exponent = expr.arguments
        quantum_literal_scalar(exponent) ||
            throw(ArgumentError("matrix compilation requires a nonnegative integer operator power"))
        degree = scalar_raw(only(exponent.arguments))
        degree isa Integer && !(degree isa Bool) && degree >= 0 ||
            throw(ArgumentError("matrix compilation requires a nonnegative integer operator power"))
        return compilation_call(^, (lower_compilation(base, context), degree))
    elseif method === adjoint
        return compilation_call(compilation_adjoint, (lower_compilation(only(expr.arguments), context),))
    elseif method in (exp, sin, cos)
        layout.storage === :sparse &&
            throw(ArgumentError("matrix exp, sin and cos require storage=:dense"))
        return compilation_call(method, (lower_compilation(only(expr.arguments), context),))
    elseif method === (-)
        return compilation_call(method, (lower_compilation(only(expr.arguments), context),))
    end
    throw(ArgumentError("unsupported operator operation in matrix compilation"))
end

function compilation_summand_count(expr)
    expr.method === (+) && return sum(compilation_summand_count, expr.arguments)
    expr.method === (-) && return compilation_summand_count(only(expr.arguments))
    return 1
end

function compilation_distributes(expr)
    method = expr.method
    method in ((+), (-), (*)) || return false
    method === (*) && any(term -> compilation_summand_count(term) > 1, expr.arguments) && return true
    return any(compilation_distributes, expr.arguments)
end

function expand_compilation_operands(expr, relations, max_terms)
    expr.method === identity && return expr
    visit = expr.method in ((+), (-), (*)) ? expand_compilation_operands : expand_compilation_expression
    children = map(child -> visit(child, relations, max_terms), expr.arguments)
    return children === expr.arguments ? expr : CanonicalExpr(expr.method, children, expr.algebra)
end

function expand_compilation_expression(expr, relations, max_terms)
    current = expand_compilation_operands(expr, relations, max_terms)
    compilation_distributes(current) || return current
    count = expansion_term_count(current, max_terms)
    count == compilation_summand_count(current) && return current
    expanded = expand(current, relations; max_terms)
    compilation_distributes(expanded) &&
        throw(ArgumentError("could not distribute the matrix expression while preserving its domains"))
    return expanded
end

"""
    compile(expr::CanonicalExpr, spaces, operators; parameters=nothing,
            free_parameters=nothing, auto_time_dependence=true, scalar=1,
            energy_shift=0, herm_check=0, max_terms=4096, storage=:auto,
            max_dims=1000, integrator=nothing)

Compile a canonical expression to a callable numerical matrix plan. `spaces`
sets tensor order, with its first space varying slowest. `operators` maps
local operators and complete scalar-free local words to square matrices.
For products on independent spaces, use an exact supplied complete local
word before falling back to its separate factors. Preserve the order of
factors on each space. The plan snapshots the matrices and returns a fresh
matrix on each call. Products of sums distribute before complete-word
lookup, including inside operator functions. `max_terms` bounds the
number of summands in a distributive expansion.
`storage` selects `:dense`, `:sparse`, or automatic storage from the
supplied bindings. `max_dims` bounds the total dimension. Matrix `exp`,
`sin`, and `cos` require dense storage.
With QuantumToolbox loaded, operator bindings may mix matrices and
`QuantumObject` operators. A plan with a `QuantumObject` binding returns
operators with subsystem dimensions in the requested tensor order.

Call the plan with finite real values in `plan.parameters` order, or pass a
dictionary keyed by `plan.keys`. Passing `parameters` as a dictionary fixes
unselected inputs at their reference values. Select runtime inputs with
`free_parameters` by Symbolics identity or unambiguous full name.
If no selection is supplied, symbols with absent or `missing` reference
values are inferred as runtime inputs.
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
With sparse storage, a positive threshold may require a dense SVD of the
nonzero defect support when sparse norm bounds cannot decide the comparison.

Supports scalar coefficients, ordered sums and products, adjoints, and matrix
`exp`, `sin`, and `cos`. Substitute operator labels before compiling. Use
`integrator=(; method=:adaptive)` to numerically evaluate supported held
scalar integrals with the optional scalar solver loaded. Integrals with
fixed kernels and endpoints are evaluated when the plan is built. Other
integrals are evaluated together by interval on each call, using the
selected parameter values for the full integration. The integration
variable is local and does not consume a runtime argument.
Matrix powers require nonnegative integer exponents.
Scalar coefficient arithmetic uses Julia's numerical functions and must
produce finite values. Explicit domain conditions and guards must be discharged
before compilation.
"""
function compile(expr::CanonicalExpr, spaces, operators::AbstractDict; parameters=nothing,
                 free_parameters=nothing, auto_time_dependence=true, scalar=1,
                 energy_shift=0, herm_check=0, max_terms=4096, storage=:auto,
                 max_dims=1000, integrator=nothing, preserve_precision::Bool=false)
    (; expanded, layout, inputs, coefficient_inputs, integrals) =
        matrix_compilation_source(expr, spaces, operators, parameters, free_parameters,
                                  auto_time_dependence, scalar, energy_shift, herm_check,
                                  max_terms, storage, max_dims, integrator)
    precision = Union{}
    if preserve_precision
        for matrix in values(layout.operators)
            precision = promote_type(precision, coefficient_float_type(eltype(matrix)))
        end
        for value in Iterators.flatten((values(inputs.fixed), (scalar, energy_shift)))
            precision = promote_type(precision, coefficient_float_type(value))
        end
        if precision !== Union{}
            scalar = coefficient_at_precision(scalar, inputs.fixed, precision)
            energy_shift = coefficient_at_precision(energy_shift, inputs.fixed, precision)
        end
    end
    context = (; layout, inputs=coefficient_inputs, coefficients=Dict{Number,Any}(), precision, preserve_precision)
    expression = lower_compilation(expanded, context)
    result = finish_compilation(expression, layout.unit, scalar, energy_shift, herm_check)
    return MatrixCompilationPlan(inputs.parameters, inputs.keys, layout.spaces, layout.dimensions,
                                 inputs, result, layout.storage, layout.backend, integrals)
end

matrix_compilation_variables(expr, held) =
    held ? collect_free_indices!(Set{Symbolics.Num}(), expr, true) :
           compilation_variables!(Set{Symbolics.Num}(), expr)

function matrix_compilation_source(expr, spaces, operators, parameters, free_parameters,
                                   auto_time_dependence, scalar, energy_shift, herm_check,
                                   max_terms, storage, max_dims, integrator)
    held = contains_held_binding(expr)
    held && integrator === nothing && throw(ArgumentError("evaluate held expressions before compiling"))
    relations = Relations()
    quantum_role(expr, relations) === :operator ||
        throw(ArgumentError("matrix compilation requires an operator endomorphism"))
    isempty(joint_domain_conditions(expr, relations)) ||
        throw(ArgumentError("resolve expression domain conditions before compiling"))
    checked_compilation_scalar(scalar)
    checked_compilation_scalar(energy_shift)
    herm_check isa Real && is_concrete_scalar(herm_check) && isfinite(herm_check) && herm_check >= 0 ||
        throw(ArgumentError("herm_check must be a finite nonnegative real threshold"))
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    options = integrator === nothing ? nothing : integral_options(integrator)
    variables = matrix_compilation_variables(expr, held)
    inputs = compilation_inputs(variables, parameters, free_parameters, auto_time_dependence)
    lowered = held ? integral_words(expr; max_terms=Int(max_terms)) : nothing
    expr = held ? lowered.expression : expr
    held && compilation_variables!(Set{Symbolics.Num}(), expr)
    expanded = expand_compilation_expression(expr, relations, Int(max_terms))
    layout = compilation_layout(expanded, spaces, operators; storage, max_dims)
    coefficient_inputs, integrals = held ? compile_integrals(lowered, inputs, options) : (inputs, ())
    return (; expanded, layout, inputs, coefficient_inputs, integrals)
end

include("numerical_operator_plan.jl")
