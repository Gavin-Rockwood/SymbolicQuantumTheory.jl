# Exact literals do not select the floating precision of numerical data.
coefficient_float_type(::Type) = Union{}
coefficient_float_type(::Type{T}) where {T<:AbstractFloat} = T
coefficient_float_type(::Type{Complex{T}}) where {T} = coefficient_float_type(T)
coefficient_float_type(value) = coefficient_float_type(typeof(value))
coefficient_float_type(value::Symbolics.Num) = coefficient_float_type(scalar_raw(value))
coefficient_float_type(value::Complex) =
    promote_type(coefficient_float_type(real(value)), coefficient_float_type(imag(value)))

function coefficient_float_type(value::SymbolicUtils.BasicSymbolic)
    raw = scalar_raw(value)
    raw === value || return coefficient_float_type(raw)
    SymbolicUtils.iscall(raw) || return Union{}
    return mapreduce(coefficient_float_type, promote_type, SymbolicUtils.arguments(raw); init=Union{})
end

function typed_compilation_coefficient(value, replacements, precision)
    T = precision === Union{} ? coefficient_float_type(value) : precision
    T === Union{} && return substitute_compilation_coefficient(value, replacements)
    compilation_scalar_syntax(value) || return substitute_compilation_coefficient(value, replacements)
    return coefficient_at_precision(value, replacements, T)
end

function coefficient_at_precision(value, replacements, ::Type{T}) where {T}
    raw = scalar_raw(value)
    if raw isa Complex
        return complex(coefficient_at_precision(real(raw), replacements, T),
                       coefficient_at_precision(imag(raw), replacements, T))
    elseif raw isa Real
        return convert(T, raw)
    elseif SymbolicUtils.issym(raw)
        wrapped = Symbolics.wrap(raw)
        fixed = get(replacements, wrapped, nothing)
        return fixed === nothing ? wrapped : convert(T, fixed)
    end

    operation = SymbolicUtils.operation(raw)
    operands = SymbolicUtils.arguments(raw)
    arguments = map(eachindex(operands)) do index
        operand = scalar_raw(operands[index])
        if operation === (^) && index == 2 && operand isa Integer
            return operand
        end
        return coefficient_at_precision(operand, replacements, T)
    end
    all(is_concrete_scalar, arguments) && return operation(arguments...)
    return Symbolics.wrap(SymbolicUtils.term(operation, map(scalar_raw, arguments)...; type=Real))
end
