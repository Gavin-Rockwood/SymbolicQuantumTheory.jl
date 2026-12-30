function assemble_numerical_arrays(entries; initial=nothing)
    result = initial
    for (weight, array) in entries
        contribution = weight * array
        result = result === nothing ? contribution : result + contribution
    end
    return result
end

struct OperatorScalarSlot
    index::Int
    literal_precision::Type
end

struct OperatorPreparationContext{L,B,I}
    layout::L
    builder::B
    integral_constants::I
end

function lower_compilation_literal(value, context::OperatorPreparationContext)
    value = substitute_compilation_coefficient(value, context.integral_constants)
    return OperatorScalarSlot(lower_numerical_scalar!(context.builder, value),
                              coefficient_float_type(value))
end

lowered_scalar(::OperatorScalarSlot) = true
lower_compilation_sum(terms, ::OperatorPreparationContext) = compilation_call(+, terms)

struct OperatorNumericalPlan{P,T,L,S,E,A,G,O}
    parameters::P
    time::T
    layout::L
    scalars::S
    expression::E
    affine::A
    integrals::G
    options::O
end

function prepare_numeric_operator(expr, systems, operators; parameters=nothing, time=nothing,
                                  scalar=1, energy_shift=0, herm_check=0, max_terms=4096,
                                  storage=:auto, max_dims=1000, integrator=nothing)
    (; expanded, layout, inputs, coefficient_inputs, integrals) =
        matrix_compilation_source(expr, systems, operators, nothing, parameters, true,
                                  scalar, energy_shift, herm_check, max_terms, storage,
                                  max_dims, integrator)
    builder = NumericalScalarBuilder(coefficient_inputs.parameters)
    context = OperatorPreparationContext(layout, builder, coefficient_inputs.fixed)
    expression = lower_compilation(expanded, context)
    entries = Tuple{AbstractMatrix,Any}[]
    affine = collect_affine_compilation!(entries, expression) && !isempty(entries) ? entries : nothing
    precision = promote_type(coefficient_float_type(scalar), coefficient_float_type(energy_shift))
    for matrix in values(layout.operators)
        precision = promote_type(precision, coefficient_float_type(eltype(matrix)))
    end
    integral_parameters = operator_integral_parameters(integrals, length(inputs.parameters))
    options = (; scalar, energy_shift, herm_check, precision, integral_parameters)
    # The embedded matrices are referenced by the lowered tree. Drop the
    # symbolically keyed dictionary after preparation.
    geometry = (; layout.spaces, layout.dimensions, layout.unit, layout.storage, layout.backend)
    return OperatorNumericalPlan(inputs.parameters, time, geometry, NumericalScalarPlan(builder),
                                 expression, affine, integrals, options)
end

operator_integral_parameters(::Tuple{}, count) = ()

function operator_integral_parameters(integrals, count)
    positions = BitSet()
    for interval in integrals.intervals
        compilation_positions!(positions, interval.lower)
        compilation_positions!(positions, interval.upper)
        for kernel in interval.group.kernels
            compilation_positions!(positions, kernel.coefficient)
        end
    end
    # The kernel's final parameter is its local integration variable.
    return Tuple(index for index in positions if index <= count)
end

struct OperatorParameterAtPrecision{T}
    precision::T
end

(coefficient::OperatorParameterAtPrecision)(value) = numerical_scalar_leaf(value, coefficient.precision)

# This cache belongs to one evaluation. A scalar instruction may be shared by
# multiple coefficients, including coefficients with different literal types.
function bind_operator_scalar!(context, slot, precision)
    return get!(context.bound, (slot, precision)) do
        node = context.instructions[slot]
        (; operation, operands, literal, parameter) = node
        if parameter > 0
            value = context.values[parameter]
            if ismissing(value)
                position = context.runtime_positions[parameter]
                return CompiledScalarCoefficient(OperatorParameterAtPrecision(precision), (position,))
            end
            return numerical_scalar_leaf(value, precision)
        elseif operation === identity
            return numerical_scalar_leaf(literal, precision)
        end
        arguments = map(index -> bind_operator_scalar!(context, index, precision), operands)
        literal === nothing || (arguments = (arguments..., literal))
        return compilation_call(operation, arguments)
    end
end

bind_operator_expression(value::CompilationLiteral, context, precision) = value

bind_operator_expression(slot::OperatorScalarSlot, workspace::AbstractVector, precision) =
    workspace[slot.index]

function bind_operator_expression(slot::OperatorScalarSlot, context, precision)
    T = precision === Union{} ? slot.literal_precision : precision
    return bind_operator_scalar!(context, slot.index, T === Union{} ? nothing : T)
end

function bind_operator_expression(node::CompiledMatrixOperation, context, precision)
    arguments = map(child -> bind_operator_expression(child, context, precision), node.arguments)
    node.operation === (+) && return compilation_sum(arguments)
    node.operation === compilation_product && return compilation_product_runs(arguments)
    return compilation_call(node.operation, arguments)
end

function (plan::OperatorNumericalPlan)(values::Tuple)
    length(values) == length(plan.parameters) ||
        throw(ArgumentError("incorrect number of numerical operator parameters"))
    precision = plan.options.precision
    for (parameter, value) in zip(plan.parameters, values)
        ismissing(value) && continue
        isequal(parameter, plan.time) &&
            throw(ArgumentError("the solver time must remain unassigned"))
        checked_runtime_value(value, parameter)
        precision = promote_type(precision, coefficient_float_type(value))
    end
    runtime = findall(ismissing, values)
    any(index -> ismissing(values[index]), plan.options.integral_parameters) &&
        throw(ArgumentError("supply values for the parameters of held scalar integrals"))
    scalar_values = compilation_integral_values(plan.integrals, values)
    context = if isempty(runtime) && precision !== Union{}
        all_values = scalar_values isa Tuple ? scalar_values : (values..., scalar_values.terminal...)
        evaluate_numerical_scalars(plan.scalars, all_values, precision)
    else
        runtime_positions = zeros(Int, length(values))
        for (index, source) in pairs(runtime)
            runtime_positions[source] = index
        end
        (; values=scalar_values, runtime_positions, plan.scalars.instructions,
           bound=Dict{Tuple{Int,Union{Type,Nothing}},Any}())
    end
    (; scalar, energy_shift, herm_check) = plan.options
    if precision !== Union{}
        scalar = numerical_scalar_leaf(scalar, precision)
        energy_shift = numerical_scalar_leaf(energy_shift, precision)
    end
    (; unit, backend, spaces, dimensions, storage) = plan.layout
    if isempty(runtime) && plan.affine !== nothing
        # With every weight fixed, Hermiticity is checked on the whole operator.
        entries = ((coefficient === nothing ? 1 : bind_operator_expression(coefficient, context, precision),
                    matrix) for (matrix, coefficient) in plan.affine)
        matrix = assemble_numerical_arrays(entries)
        result = iszero(scalar) ? scalar * zero(unit) :
                 compilation_hermiticity(scalar * (compilation_shifted_zero(unit, energy_shift) + matrix),
                                         herm_check)
        return compilation_wrap(backend, result)
    end
    expression = bind_operator_expression(plan.expression, context, precision)
    result = finish_compilation(expression, unit, scalar, energy_shift, herm_check)
    if isempty(runtime)
        matrix = allocate_compilation_result(prepare_compilation_evaluation(result), ())
        return compilation_wrap(backend, matrix)
    end
    parameters = Tuple(plan.parameters[index] for index in runtime)
    inputs = CompilationInputs(parameters, parameters, Dict{Symbolics.Num,Number}(), true)
    compiled = MatrixCompilationPlan(parameters, parameters, spaces, dimensions, inputs,
                                     result, storage, backend, ())
    time = plan.time !== nothing && any(isequal(plan.time), parameters) ? plan.time : nothing
    return numeric_operator_evolution(compiled, time)
end
