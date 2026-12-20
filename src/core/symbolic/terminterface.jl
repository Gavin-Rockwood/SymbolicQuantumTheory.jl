import TermInterface

const CoreTerm = Union{Map,Point,ScalarQuotient}

TermInterface.iscall(value::CoreTerm) = value.method !== identity
TermInterface.isexpr(value::CoreTerm) = TermInterface.iscall(value)
TermInterface.operation(value::CoreTerm) = value.method
TermInterface.arguments(value::CoreTerm) = value.arguments
TermInterface.head(value::CoreTerm) = TermInterface.operation(value)
TermInterface.children(value::CoreTerm) = TermInterface.arguments(value)

# Use the immutable original expression to keep its type and declarations
# available when a traversal rebuilds the same constructor.
TermInterface.metadata(value::CoreTerm) = value

function TermInterface.maketerm(::Type{T}, method, arguments, original::T) where {T<:CoreTerm}
    method === original.method || throw(ArgumentError("term head differs from the original constructor"))
    operands = Tuple(arguments)
    operands === original.arguments && return original
    relations = Relations()
    result = rebuild_expression(original, operands, relations)
    valid_symbolic_replacement(original, result, relations) ||
        throw(ArgumentError("rebuilt term would change established guarantees or domain conditions"))
    return result
end

function TermInterface.maketerm(::Type{T}, method, arguments, ::Nothing) where {T<:CoreTerm}
    result = construct_core_term(method, Tuple(arguments))
    result isa T || throw(ArgumentError("constructor does not produce a term of type $T"))
    return result
end

construct_core_term(::typeof(∘), arguments::Tuple{Map,Map}) = (∘)(arguments...)
construct_core_term(::typeof(identitymap), arguments::Tuple{AbstractSpace}) = identitymap(arguments...)
construct_core_term(::typeof(evaluate), arguments::Tuple{Map,Any}) = evaluate(arguments...)
construct_core_term(::typeof(guarded_divide), arguments::Tuple{GuardedScalar,GuardedScalar}) =
    guarded_divide(arguments...)
construct_core_term(method, arguments) = throw(ArgumentError("unsupported core term constructor"))

function valid_symbolic_replacement(before, after, relations::Relations)
    valid_replacement(before, after, relations) || return false
    before isa Map && before.signature != after.signature && return false
    return preserves_guarantees(before, after, relations)
end
