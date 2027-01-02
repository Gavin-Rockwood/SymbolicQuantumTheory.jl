struct UnsupportedNumericalScalar <: Exception
    message::String
end

Base.showerror(io::IO, error::UnsupportedNumericalScalar) = print(io, error.message)

# Each instruction reads only earlier slots in its caller-owned workspace.
struct NumericalScalarInstruction
    operation::Function
    operands::Tuple{Vararg{Int}}
    literal::Union{Nothing,Number}
    parameter::Int
end

struct NumericalScalarBuilder
    parameters::Dict{Symbolics.Num,Int}
    instructions::Vector{NumericalScalarInstruction}
    calls::IdDict{SymbolicUtils.BasicSymbolic,Int}
    leaves::Dict{Tuple{DataType,Number},Int}
    roots::BitSet
end

function NumericalScalarBuilder(parameters)
    all(compilation_parameter, parameters) && allunique(parameters) ||
        throw(ArgumentError("numerical scalar parameters must be distinct atomic real variables"))
    return NumericalScalarBuilder(Dict(parameter => slot for (slot, parameter) in enumerate(parameters)),
                                  NumericalScalarInstruction[], IdDict{SymbolicUtils.BasicSymbolic,Int}(),
                                  Dict{Tuple{DataType,Number},Int}(), BitSet())
end

function push_numerical_scalar!(builder, instruction)
    push!(builder.instructions, instruction)
    return length(builder.instructions)
end

function lower_numerical_scalar_node!(builder, value)
    raw = scalar_raw(value)
    if raw isa Number && is_concrete_scalar(raw)
        checked_compilation_scalar(raw)
        return get!(builder.leaves, (typeof(raw), raw)) do
            literal = isbits(raw) ? raw : deepcopy(raw)
            push_numerical_scalar!(builder, NumericalScalarInstruction(identity, (), literal, 0))
        end
    elseif raw isa Complex
        left = lower_numerical_scalar_node!(builder, real(raw))
        right = lower_numerical_scalar_node!(builder, imag(raw))
        return push_numerical_scalar!(builder, NumericalScalarInstruction(complex, (left, right), nothing, 0))
    end
    raw isa SymbolicUtils.BasicSymbolic ||
        throw(UnsupportedNumericalScalar("unsupported numerical scalar value $(repr(value))"))
    return get!(builder.calls, raw) do
        if SymbolicUtils.issym(raw)
            parameter = get(builder.parameters, Symbolics.wrap(raw), 0)
            parameter > 0 ||
                throw(ArgumentError("unresolved numerical scalar parameter $(repr(value))"))
            return push_numerical_scalar!(builder, NumericalScalarInstruction(identity, (), nothing, parameter))
        end
        SymbolicUtils.iscall(raw) ||
            throw(UnsupportedNumericalScalar("unsupported numerical scalar value $(repr(value))"))
        operation = SymbolicUtils.operation(raw)
        compilation_scalar_operation(operation) ||
            throw(UnsupportedNumericalScalar("unsupported numerical scalar operation $(repr(operation))"))
        operands = SymbolicUtils.arguments(raw)
        if operation === (^) && length(operands) == 2 && scalar_raw(operands[2]) isa Integer
            base = lower_numerical_scalar_node!(builder, operands[1])
            exponent = scalar_raw(operands[2])
            return push_numerical_scalar!(builder, NumericalScalarInstruction(^, (base,), exponent, 0))
        end
        slots = Tuple(lower_numerical_scalar_node!(builder, operand) for operand in operands)
        return push_numerical_scalar!(builder, NumericalScalarInstruction(operation, slots, nothing, 0))
    end
end

function lower_numerical_scalar!(builder::NumericalScalarBuilder, value)
    slot = lower_numerical_scalar_node!(builder, value)
    push!(builder.roots, slot)
    return slot
end

struct NumericalScalarPlan
    instructions::Vector{NumericalScalarInstruction}
    roots::Vector{Int}
    parameter_count::Int
end

NumericalScalarPlan(builder::NumericalScalarBuilder) =
    NumericalScalarPlan(copy(builder.instructions), collect(builder.roots), length(builder.parameters))

numerical_scalar_leaf(value, ::Nothing) = value
numerical_scalar_leaf(value::Real, ::Type{T}) where {T<:AbstractFloat} = convert(T, value)
numerical_scalar_leaf(value::Complex, ::Type{T}) where {T<:AbstractFloat} = convert(Complex{T}, value)

@inline function run_numerical_scalar(node, workspace, parameters, precision)
    (; operation, operands, literal, parameter) = node
    if parameter > 0
        value = parameters[parameter]
        compilation_real_value(value) ||
            throw(ArgumentError("an active numerical scalar parameter requires a finite concrete real value"))
        return numerical_scalar_leaf(value, precision)
    end
    operation === identity && return numerical_scalar_leaf(literal, precision)
    literal === nothing || return workspace[only(operands)] ^ literal
    length(operands) == 1 && return operation(workspace[operands[1]])
    length(operands) == 2 && return operation(workspace[operands[1]], workspace[operands[2]])
    return operation(map(slot -> workspace[slot], operands)...)
end

numerical_scalar_workspace(::Nothing, size) = Vector{Number}(undef, size)
numerical_scalar_workspace(::Type{T}, size) where {T<:AbstractFloat} =
    Vector{Union{T,Complex{T}}}(undef, size)

function numerical_scalar_dependencies(plan, slots)
    active = falses(length(plan.instructions))
    for slot in slots
        active[slot] = true
    end
    for slot in reverse(eachindex(active))
        active[slot] || continue
        for operand in plan.instructions[slot].operands
            active[operand] = true
        end
    end
    return active
end

function evaluate_numerical_scalars(plan::NumericalScalarPlan, values::Tuple, precision=nothing; slots=nothing)
    length(values) == plan.parameter_count ||
        throw(ArgumentError("incorrect number of numerical scalar parameters"))
    workspace = numerical_scalar_workspace(precision, length(plan.instructions))
    active = slots === nothing ? nothing : numerical_scalar_dependencies(plan, slots)
    for (slot, instruction) in pairs(plan.instructions)
        active === nothing || active[slot] || continue
        workspace[slot] = run_numerical_scalar(instruction, workspace, values, precision)
    end
    for slot in (slots === nothing ? plan.roots : slots)
        checked_compilation_scalar(workspace[slot])
    end
    return workspace
end
