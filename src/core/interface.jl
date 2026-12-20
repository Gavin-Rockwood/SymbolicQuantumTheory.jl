"""Check whether the requested kind of structure is available."""
function hasstructure end

"""Retrieve a declared structure, requiring an explicit choice when ambiguous."""
function structure end

"""Check whether a property with the supplied parameters is explicitly declared."""
function hasprop end

"""Check whether an object meets a space's membership requirements."""
function belongs end

"""Check whether the available evidence establishes a property."""
function satisfies end

# Declarations keep their input order for inspection. Identity uses sets.
declaration_set(declarations::Tuple) = Set(declarations)
unique_declarations(declarations::Tuple) = Tuple(unique(declarations))

# Symbols, strings and type objects have stable identity despite their
# runtime representations. Other defining data must be deeply immutable.
check_defining_data(::Union{Symbol,String,Type}) = nothing

function check_defining_data(value)
    ismutable(value) && throw(ArgumentError("defining data must be immutable"))
    for index in 1:fieldcount(typeof(value))
        check_defining_data(getfield(value, index))
    end
    return nothing
end
