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

const SCALAR_COMPILATION_MEMO_LIMIT = 16_384

# Key the shared symbolic nodes by identity so the lookup does not walk the
# expression. An instance belongs to one set of replacements and one precision.
struct CompilationScalarMemo{T,V}
    replacements::V
    syntax::IdDict{SymbolicUtils.BasicSymbolic,Bool}
    results::IdDict{SymbolicUtils.BasicSymbolic,Number}
end

CompilationScalarMemo(values, ::Type{T}) where {T} =
    CompilationScalarMemo{T,typeof(values)}(values, IdDict{SymbolicUtils.BasicSymbolic,Bool}(),
                                           IdDict{SymbolicUtils.BasicSymbolic,Number}())

function memoized_compilation_scalar_syntax(value, cache)
    raw = scalar_raw(value)
    if raw isa Complex
        return memoized_compilation_scalar_syntax(real(raw), cache) &&
               memoized_compilation_scalar_syntax(imag(raw), cache)
    elseif !(raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw))
        return compilation_scalar_syntax(raw)
    end
    saved = get(cache, raw, nothing)
    saved === nothing || return saved
    accepted = compilation_scalar_operation(SymbolicUtils.operation(raw)) &&
               all(arg -> memoized_compilation_scalar_syntax(arg, cache), SymbolicUtils.arguments(raw))
    length(cache) < SCALAR_COMPILATION_MEMO_LIMIT && (cache[raw] = accepted)
    return accepted
end

function typed_compilation_coefficient(value, memo::CompilationScalarMemo{T}) where {T}
    memoized_compilation_scalar_syntax(value, memo.syntax) ||
        return substitute_compilation_coefficient(value, memo.replacements)
    return coefficient_at_precision(value, memo.replacements, T, memo.results)
end

function coefficient_at_precision(value, replacements, ::Type{T}, cache=nothing) where {T}
    raw = scalar_raw(value)
    if raw isa Complex
        return complex(coefficient_at_precision(real(raw), replacements, T, cache),
                       coefficient_at_precision(imag(raw), replacements, T, cache))
    elseif raw isa Real
        return convert(T, raw)
    elseif SymbolicUtils.issym(raw)
        wrapped = Symbolics.wrap(raw)
        fixed = get(replacements, wrapped, nothing)
        return fixed === nothing ? wrapped : convert(T, fixed)
    end

    if cache !== nothing
        saved = get(cache, raw, nothing)
        saved === nothing || return saved
    end
    operation = SymbolicUtils.operation(raw)
    operands = SymbolicUtils.arguments(raw)
    arguments = map(eachindex(operands)) do index
        operand = scalar_raw(operands[index])
        if operation === (^) && index == 2 && operand isa Integer
            return operand
        end
        return coefficient_at_precision(operand, replacements, T, cache)
    end
    result = all(is_concrete_scalar, arguments) ? operation(arguments...) :
             Symbolics.wrap(SymbolicUtils.term(operation, map(scalar_raw, arguments)...; type=Real))
    if cache !== nothing && length(cache) < SCALAR_COMPILATION_MEMO_LIMIT
        cache[raw] = result
    end
    return result
end
