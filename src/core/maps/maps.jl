abstract type AbstractMap end

"""
    Map(name, function_space; signature, properties=())
    Map(name, domain, codomain; signature, properties=())

Declare a symbolic map. The default signature has one unmarked slot whose
space is the domain.
"""
struct Map <: AbstractMap
    method::Function
    arguments::Tuple
    space::AbstractSpace
    signature::Signature
    properties::Tuple{Vararg{Property}}

    function Map(method::Function, arguments::Tuple, space::AbstractSpace, signature::Signature,
                 properties::Tuple{Vararg{Property}})
        check_defining_data(method)
        check_defining_data(arguments)
        check_defining_data(space)
        validate_signature(signature, domain(space))
        validate_function_signature(signature, function_structure(space))
        for property in properties
            validate_membership(space, property)
        end
        declarations = normalize_map_properties(method, space, signature, properties)
        return new(method, arguments, space, signature, declarations)
    end
end

check_defining_data(::Map) = nothing

default_signature(space::AbstractSpace) = default_signature(function_structure(space))
default_signature(data::AbstractFunctionSpace) = Signature((domain(data),))
validate_function_signature(signature::Signature, data::AbstractFunctionSpace) = nothing

Map(name::Symbol, space::AbstractSpace; signature=default_signature(space), properties=()) =
    Map(identity, (name,), space, signature, properties)

Map(name::Symbol, source::AbstractSpace, target::AbstractSpace; kwargs...) =
    Map(name, Maps(source, target); kwargs...)

Map(name::Symbol, space::AbstractSpace, signature::Signature; properties=()) =
    Map(name, space; signature, properties)

Map(name::Symbol, source::AbstractSpace, target::AbstractSpace, signature::Signature; properties=()) =
    Map(name, source, target; signature, properties)

domain(map::Map) = domain(map.space)
codomain(map::Map) = codomain(map.space)

function Base.getproperty(map::Map, name::Symbol)
    name === :domain && return domain(map)
    name === :codomain && return codomain(map)
    return getfield(map, name)
end

Base.propertynames(::Map, ::Bool=false) = (:method, :arguments, :space, :signature, :properties,
                                           :domain, :codomain)

"""Construct the mathematical identity map on `space`."""
identitymap(space::AbstractSpace) =
    Map(identitymap, (space,), Maps(space, space), Signature((space,)), ())

# Used only for factors other than explicit identities and compositions.
atomic_map_identity(map::Map) =
    (map.method, map.arguments, map.space, map.signature, declaration_identity(map.properties))
