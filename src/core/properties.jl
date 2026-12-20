"""
    Property(predicate, parameters...)

An explicit declaration identified by its predicate and ordered parameters.
The predicate and its parameters must contain only immutable defining data.
"""
struct Property{P,A<:Tuple}
    predicate::P
    parameters::A

    function Property(predicate, parameters...)
        check_defining_data(predicate)
        check_defining_data(parameters)
        return new{typeof(predicate),typeof(parameters)}(predicate, parameters)
    end
end

check_defining_data(::Property) = nothing

function Base.isequal(left::Property, right::Property)
    return isequal(left.predicate, right.predicate) &&
           isequal(left.parameters, right.parameters)
end

Base.:(==)(left::Property, right::Property) = isequal(left, right)
Base.hash(property::Property, seed::UInt) =
    hash((Property, property.predicate, property.parameters), seed)
