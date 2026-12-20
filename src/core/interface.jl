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

unique_declarations(declarations::Union{Tuple{},Tuple{Any}}) = declarations

function unique_declarations(declarations::Tuple{Any,Any})
    a, b = declarations
    return isequal(a, b) ? (a,) : declarations
end

function unique_declarations(declarations::Tuple{Any,Any,Any})
    a, b, c = declarations
    if isequal(a, b)
        return isequal(a, c) ? (a,) : (a, c)
    end
    return isequal(a, c) || isequal(b, c) ? (a, b) : declarations
end

# Stored declarations are already distinct. A set of at most one element
# can use its tuple directly for equality and hashing.
declaration_identity(declarations::Union{Tuple{},Tuple{Any}}) = declarations
declaration_identity(declarations::Tuple) = declaration_set(declarations)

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
