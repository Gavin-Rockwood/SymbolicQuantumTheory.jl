abstract type AbstractSpace end

"""
    Space(name::Symbol; properties=())
    Space(underlying::AbstractSpace, declarations; properties=())

Declare a named space or equip an underlying space with a structure or tuple
of structures. Defining data and declarations must be immutable. Declaring
the same structure or property repeatedly has no effect on structural identity.
"""
struct Space{S,M,A<:Tuple,U,P<:Tuple,D<:Tuple} <: AbstractSpace
    method::M
    arguments::A
    underlying::U
    properties::P
    structures::D

    function Space(method, arguments::Tuple, underlying,
                   properties::Tuple{Vararg{Property}},
                   structures::Tuple{Vararg{AbstractStructure}})
        if method === Space
            underlying isa AbstractSpace && arguments === (underlying,) ||
                throw(ArgumentError("a structured space records its underlying space as its operand"))
        end
        check_defining_data(method)
        check_defining_data(arguments)
        check_defining_data(underlying)
        check_defining_data(structures)
        any(value -> value isa NoStructure, structures) &&
            throw(ArgumentError("NoStructure is reserved for bare spaces"))
        declarations = unique_declarations(structures)
        validate_space_construction(method, arguments, declarations)
        declared_properties = unique_declarations(properties)
        kind = isempty(declarations) ? NoStructure :
               length(declarations) == 1 ? typeof(only(declarations)) : typeof(declarations)
        return new{kind,typeof(method),typeof(arguments),typeof(underlying),
                   typeof(declared_properties),typeof(declarations)}(
            method, arguments, underlying, declared_properties, declarations)
    end
end

validate_space_construction(method, arguments, declarations) = nothing
space_identity_structures(method, declarations) = declaration_identity(declarations)
space_identity_arguments(method, arguments) = arguments

check_defining_data(::Space) = nothing

Space(name::Symbol; properties=()) = Space(identity, (name,), nothing, properties, ())

Space(underlying::AbstractSpace, declaration::AbstractStructure; properties=()) =
    Space(underlying, (declaration,); properties)

function Space(underlying::AbstractSpace, declarations::Tuple{Vararg{AbstractStructure}};
               properties=())
    isempty(declarations) && throw(ArgumentError("at least one structure is required"))
    return Space(Space, (underlying,), underlying, properties, declarations)
end

space_identity_arguments(space::Space) = space_identity_arguments(space.method, space.arguments)
space_identity_structures(space::Space) = space_identity_structures(space.method, space.structures)

# The structured-space constructor already stores the underlying space as its
# sole argument. Including it again repeats the same work at every layer.
space_identity_underlying(space::Space) = space.method === Space ? nothing : space.underlying

function Base.isequal(left::Space, right::Space)
    left === right && return true
    return isequal(left.method, right.method) &&
           isequal(space_identity_arguments(left), space_identity_arguments(right)) &&
           isequal(space_identity_underlying(left), space_identity_underlying(right)) &&
           isequal(space_identity_structures(left), space_identity_structures(right)) &&
           isequal(declaration_identity(left.properties), declaration_identity(right.properties))
end

Base.:(==)(left::Space, right::Space) = isequal(left, right)

function Base.hash(space::Space, seed::UInt)
    seed = hash(declaration_identity(space.properties), hash(Space, seed))
    seed = hash(space_identity_structures(space), seed)
    seed = hash(space_identity_underlying(space), seed)
    seed = hash(space_identity_arguments(space), seed)
    return hash(space.method, seed)
end

hasprop(space::Space, property::Property) =
    any(declaration -> isequal(declaration, property), space.properties)

satisfies(space::Space, property::Property) =
    hasprop(space, property) || space_guarantees(space, property)

hasstructure(space::Space, kind::Type{<:AbstractStructure}) =
    any(declaration -> declaration isa kind, space.structures)

function structure(space::Space, kind::Type{<:AbstractStructure})
    matches = filter(declaration -> declaration isa kind, space.structures)
    isempty(matches) && throw(ArgumentError("space has no structure of kind $kind"))
    length(matches) == 1 ||
        throw(ArgumentError("multiple structures match $kind, so select a declaration explicitly"))
    return only(matches)
end

function structure(space::Space, kind::Type{<:AbstractStructure},
                   selection::AbstractStructure)
    for declaration in space.structures
        if declaration isa kind && isequal(declaration, selection)
            return declaration
        end
    end
    throw(ArgumentError("selected structure is not a declared structure of kind $kind"))
end

function Base.show(io::IO, space::Space)
    if space.method === identity
        print(io, only(space.arguments))
    elseif space.method === Space
        print(io, "Space(")
        show(io, space.underlying)
        for declaration in space.structures
            print(io, ", ")
            show(io, declaration)
        end
        print(io, ')')
    else
        print(io, space.method, '(')
        for (index, operand) in enumerate(space.arguments)
            index == 1 || print(io, ", ")
            show(io, operand)
        end
        print(io, ')')
    end
end
