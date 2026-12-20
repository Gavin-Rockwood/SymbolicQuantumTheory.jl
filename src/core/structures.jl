"""
Base type for structure kinds. Define an immutable subtype and store its
defining data directly in its fields. By default, identity compares the
concrete type and its fields in order.
"""
abstract type AbstractStructure end

"""Structure parameter for a bare space."""
struct NoStructure <: AbstractStructure end

structure_data(value::AbstractStructure) =
    ntuple(index -> getfield(value, index), fieldcount(typeof(value)))

function Base.isequal(left::AbstractStructure, right::AbstractStructure)
    return typeof(left) === typeof(right) &&
           isequal(structure_data(left), structure_data(right))
end

Base.:(==)(left::AbstractStructure, right::AbstractStructure) = isequal(left, right)
Base.hash(value::AbstractStructure, seed::UInt) =
    hash((typeof(value), structure_data(value)), seed)
