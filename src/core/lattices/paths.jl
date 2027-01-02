"""
    link_index(geometry, link)

Return the signed index of a declared physical link. The index is
positive for the stored orientation and negative for its reverse.
Parallel images have distinct absolute indices.
"""
link_index(geometry::LatticeGeometry, link::LatticeLink) = declared_link_index(links(geometry), link)

function declared_link_index(declared, link)
    forward = findfirst(isequal(link), declared)
    forward === nothing || return forward
    backward = findfirst(isequal(reverse(link)), declared)
    backward === nothing && throw(ArgumentError("a path link must be a declared link or its reverse"))
    return -backward
end

lattice_path_index(geometry, index::Integer) = checked_lattice_link_index(links(geometry), index)

function checked_lattice_link_index(declared, index)
    index isa Integer && !(index isa Bool) && -length(declared) <= index <= length(declared) && !iszero(index) ||
        throw(ArgumentError("path link index must be a nonzero signed index of a declared link"))
    return Int(index)
end

lattice_path_index(geometry, link) = link_index(geometry, geometry_link(link))

lattice_path_link(geometry, index) = oriented_lattice_link(links(geometry), index)

function oriented_lattice_link(declared, index)
    link = declared[abs(index)]
    return index < 0 ? reverse(link) : link
end

struct LatticePath{G,I,S}
    geometry::G
    indices::I
    source::Int
    target::Int
    shift::S

    function LatticePath(geometry::LatticeGeometry, indices::Tuple, source::Int,
                         target::Int, shift::Tuple, ::Val{:checked})
        return new{typeof(geometry),typeof(indices),typeof(shift)}(geometry, indices, source, target, shift)
    end
end

function lattice_path_start(geometry, source)
    index = lattice_extent(source)
    index in sites(geometry) || throw(ArgumentError("path source must be a site in the geometry"))
    return index
end

"""
    LatticePath(geometry, steps; source=nothing)

Build an oriented path in travel order. Each step is either a declared
LatticeLink (or its reverse) or a signed index into links(geometry). The
target site of each step must be the source site of the next. An empty
path requires an explicit source. A nonempty path infers it unless supplied.

The source and target are quotient site labels. The shift tuple gives the
cumulative image displacement in units of the cell translations. The
indices tuple retains each physical link and its orientation.
"""
function LatticePath(geometry::LatticeGeometry, steps; source=nothing)
    lattice_sequence(steps) || throw(ArgumentError("path steps must be a tuple or vector"))
    indices = map(step -> lattice_path_index(geometry, step), Tuple(steps))
    if isempty(indices)
        source === nothing && throw(ArgumentError("an empty path needs a source site"))
        start = lattice_path_start(geometry, source)
    else
        start = lattice_path_link(geometry, first(indices)).source
        if source !== nothing && lattice_path_start(geometry, source) != start
            throw(ArgumentError("path source does not match the first step"))
        end
    end

    current, shifts = trace_lattice_path(links(geometry), indices, start, length(geometry.periods))
    all(value -> -typemax(Int) <= value <= typemax(Int), shifts) ||
        throw(OverflowError("the cumulative path shift exceeds the reversible Int range"))
    shift = Tuple(Int(value) for value in shifts)
    return LatticePath(geometry, indices, start, current, shift, Val(:checked))
end

function trace_lattice_path(declared, indices, start, period_count)
    current = start
    shifts = [big(0) for _ in 1:period_count]
    for index in indices
        link = oriented_lattice_link(declared, index)
        link.source == current || throw(ArgumentError("consecutive path links must share an endpoint"))
        current = link.target
        for k in eachindex(shifts)
            shifts[k] += link.shift[k]
        end
    end
    return current, shifts
end

Base.length(path::LatticePath) = length(path.indices)
Base.isempty(path::LatticePath) = isempty(path.indices)
links(path::LatticePath) = map(index -> lattice_path_link(path.geometry, index), path.indices)

function Base.reverse(path::LatticePath)
    return LatticePath(path.geometry, map(-, reverse(path.indices)), path.target,
                       path.source, map(-, path.shift), Val(:checked))
end

"""
    compose_paths(first, second, rest...)

Concatenate paths on the same geometry in travel order, with matching
consecutive endpoints. Image shifts add when the second path starts at
the image reached by the first.
"""
function compose_paths(first::LatticePath, second::LatticePath, rest::LatticePath...)
    paths = (first, second, rest...)
    current = first.source
    for path in paths
        path.geometry === first.geometry || throw(ArgumentError("paths must use the same geometry"))
        path.source == current || throw(ArgumentError("consecutive paths must share an endpoint"))
        current = path.target
    end
    indices = Tuple(Iterators.flatten(path.indices for path in paths))
    return LatticePath(first.geometry, indices; source=first.source)
end

"""Return the complete displacement between a path's start and its final image."""
displacement(path::LatticePath) =
    lattice_image_displacement(path.geometry, path.source, path.target, path.shift)

"""Return the cumulative period shift of a path closed on the quotient lattice."""
function winding(path::LatticePath)
    path.source == path.target || throw(ArgumentError("winding requires a closed quotient path"))
    return path.shift
end
