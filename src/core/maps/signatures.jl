"""
    Signature(spaces; field=nothing, linear=(), conjugate_linear=())

An ordered tuple of input spaces with optional scalar rules for slot indices
starting at one. Marked slots require a field and the index sets must be disjoint.
"""
struct Signature
    spaces::Tuple{Vararg{AbstractSpace}}
    field::Union{Nothing,AbstractSpace}
    linear::Tuple{Vararg{Int}}
    conjugate_linear::Tuple{Vararg{Int}}

    function Signature(spaces::Tuple{Vararg{AbstractSpace}},
                       field::Union{Nothing,AbstractSpace}, linear, conjugate_linear)
        isempty(spaces) && throw(ArgumentError("a signature needs at least one slot"))
        check_defining_data(spaces)
        check_defining_data(field)
        linear_indices = signature_indices(linear, length(spaces))
        conjugate_indices = signature_indices(conjugate_linear, length(spaces))
        any(in(conjugate_indices), linear_indices) &&
            throw(ArgumentError("a slot cannot be both linear and conjugate-linear"))
        if field === nothing && !(isempty(linear_indices) && isempty(conjugate_indices))
            throw(ArgumentError("marked slots require a field"))
        end
        return new(spaces, field, linear_indices, conjugate_indices)
    end
end

Signature(spaces::Tuple; field=nothing, linear=(), conjugate_linear=()) =
    Signature(spaces, field, linear, conjugate_linear)

function signature_indices(indices, count)
    (indices isa Tuple || indices isa AbstractVector || indices isa AbstractSet) ||
        throw(ArgumentError("slot indices must be a tuple, vector or set"))
    all(index -> index isa Integer && !(index isa Bool) && 1 <= index <= count, indices) ||
        throw(ArgumentError("slot indices must be integers from 1 to $count"))
    return Tuple(sort!(unique(Int[index for index in indices])))
end

signature_identity(signature::Signature) =
    (signature.spaces, signature.field, signature.linear, signature.conjugate_linear)

Base.isequal(left::Signature, right::Signature) =
    isequal(signature_identity(left), signature_identity(right))
Base.:(==)(left::Signature, right::Signature) = isequal(left, right)
Base.hash(signature::Signature, seed::UInt) = hash(signature_identity(signature), hash(Signature, seed))

function validate_signature(signature::Signature, input_space::AbstractSpace)
    if is_product_space(input_space)
        if length(signature.spaces) == 1
            isequal(only(signature.spaces), input_space) ||
                throw(ArgumentError("the signature slot space must equal the map domain"))
        else
            ordered = Tuple(Iterators.flatten(map(product_factors, signature.spaces)))
            isequal(ordered, factors(input_space)) ||
                throw(ArgumentError("signature slots must follow the ordered factors of the map domain"))
        end
        return signature
    end
    length(signature.spaces) == 1 ||
        throw(ArgumentError("multiple signature slots require a Cartesian product domain"))
    isequal(only(signature.spaces), input_space) ||
        throw(ArgumentError("the signature slot space must equal the map domain"))
    return signature
end
