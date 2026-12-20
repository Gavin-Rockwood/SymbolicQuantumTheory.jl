"""A structure supplying the endpoints of the maps in a function space."""
abstract type AbstractFunctionSpace <: AbstractStructure end

"""The structure of the space of all maps between two endpoints."""
struct MapSpace <: AbstractFunctionSpace
    domain::AbstractSpace
    codomain::AbstractSpace
end

"""Construct the space of all maps from `source` to `target`."""
Maps(source::AbstractSpace, target::AbstractSpace) =
    Space(Maps, (source, target), nothing, (), (MapSpace(source, target),))

function validate_space_construction(::typeof(Maps), arguments, declarations)
    if !(length(declarations) == 1 && only(declarations) isa MapSpace &&
         arguments === (domain(only(declarations)), codomain(only(declarations))))
        throw(ArgumentError("Maps must store its endpoints as both operands and structure data"))
    end
    return nothing
end

# For Maps, the operands already capture all defining structure data.
space_identity_structures(::typeof(Maps), declarations) = nothing

domain(data::MapSpace) = data.domain
codomain(data::MapSpace) = data.codomain

is_function_space(::AbstractSpace) = false

function is_function_space(space::Space)
    return hasstructure(space, AbstractFunctionSpace) ||
           (space.underlying isa AbstractSpace && is_function_space(space.underlying))
end

function function_structure(space::Space)
    underlying = space.underlying
    if !hasstructure(space, AbstractFunctionSpace) && underlying isa Space
        return function_structure(underlying)
    end
    data = structure(space, AbstractFunctionSpace)
    if underlying isa AbstractSpace && is_function_space(underlying)
        base = function_structure(underlying)
        if !isequal(domain(data), domain(base)) || !isequal(codomain(data), codomain(base))
            throw(ArgumentError("a function-space structure must preserve its underlying endpoints"))
        end
    end
    return data
end

function function_structure(::AbstractSpace)
    throw(ArgumentError("expected a function space"))
end

domain(space::Space) = domain(function_structure(space))
codomain(space::Space) = codomain(function_structure(space))
