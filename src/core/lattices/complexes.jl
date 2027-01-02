import SparseArrays

struct LatticeComplex{L,P}
    lattice::Lattice
    _links::L
    _plaquettes::P

    function LatticeComplex(lattice::Lattice, links::Tuple, faces::Tuple, ::Val{:checked})
        return new{typeof(links),typeof(faces)}(lattice, links, faces)
    end
end

sites(complex::LatticeComplex) = sites(complex.lattice)
bonds(complex::LatticeComplex) = bonds(complex.lattice)
links(complex::LatticeComplex) = complex._links
link_index(complex::LatticeComplex, link::LatticeLink) = declared_link_index(links(complex), link)

"""Return the ordered tuple of plaquette boundaries as signed link-index tuples."""
plaquettes(complex::LatticeComplex) = complex._plaquettes

function check_plaquette_closure(source, target, shift)
    source == target && all(iszero, shift) ||
        throw(ArgumentError("a plaquette boundary must close in the lifted lattice"))
    return nothing
end

function plaquette_indices(path::LatticePath, declared, period_count, geometry)
    path.geometry === geometry || throw(ArgumentError("a plaquette path must use the same geometry"))
    isempty(path) && throw(ArgumentError("a plaquette boundary must contain at least one link"))
    check_plaquette_closure(path.source, path.target, path.shift)
    return path.indices
end

function plaquette_indices(face, declared, period_count, geometry)
    lattice_sequence(face) && !isempty(face) ||
        throw(ArgumentError("a plaquette boundary must be a nonempty tuple or vector of signed link indices"))
    indices = map(index -> checked_lattice_link_index(declared, index), Tuple(face))
    source = oriented_lattice_link(declared, first(indices)).source
    target, shift = trace_lattice_path(declared, indices, source, period_count)
    check_plaquette_closure(source, target, shift)
    return indices
end

function attach_lattice_plaquettes(lattice, declared, faces, period_count, geometry)
    lattice_sequence(faces) || throw(ArgumentError("plaquettes must be a tuple or vector"))
    paths = map(face -> plaquette_indices(face, declared, period_count, geometry), Tuple(faces))
    return LatticeComplex(lattice, declared, paths, Val(:checked))
end

"""
    LatticeComplex(lattice, faces; links=nothing)
    LatticeComplex(geometry, faces)

Attach explicit plaquettes to a lattice. A face is a nonempty sequence of
signed indices into the ordered physical links. A face on an embedding
may also be supplied as a LatticePath on that geometry.

Without explicit links, the coordinate-free form takes one link per
stored bond in its stored orientation. With explicit links, all shifts
use the same rank, inferred from the first link. Each face must close at
its starting site and have zero net image shift. Repeated traversals are
allowed. The order of the supplied faces fixes their indices.
"""
function LatticeComplex(lattice::Lattice, faces; links=nothing)
    declared = declared_lattice_links(lattice, links)
    period_count = isempty(declared) ? 0 : length(first(declared).shift)
    links === nothing || check_lattice_links(lattice, declared, period_count)
    return attach_lattice_plaquettes(lattice, declared, faces, period_count, nothing)
end

function LatticeComplex(geometry::LatticeGeometry, faces)
    return attach_lattice_plaquettes(geometry.lattice, links(geometry), faces, length(geometry.periods), geometry)
end

function vertex_boundary_matrix(lattice, declared)
    rows, columns, values = Int[], Int[], Int[]
    for (i, link) in pairs(declared)
        link.source == link.target && continue
        push!(rows, link.source, link.target)
        push!(columns, i, i)
        push!(values, -1, 1)
    end
    return SparseArrays.sparse(rows, columns, values, length(lattice), length(declared))
end

"""
    boundary_matrix(geometry, 1)
    boundary_matrix(complex, degree)

Return a sparse integer boundary matrix. Degree 1 uses sites as rows and
physical links as columns, with −1 at a link's source and +1 at its
target. A quotient self-link has zero boundary. Degree 2 uses links as
rows and plaquettes as columns, summing the signed link occurrences in
each boundary path.
"""
function boundary_matrix(geometry::LatticeGeometry, degree::Integer)
    degree == 1 && !(degree isa Bool) ||
        throw(ArgumentError("lattice geometry supports only the degree-1 boundary"))
    return vertex_boundary_matrix(geometry.lattice, links(geometry))
end

function boundary_matrix(complex::LatticeComplex, degree::Integer)
    !(degree isa Bool) && degree in (1, 2) ||
        throw(ArgumentError("lattice complexes support degree-1 and degree-2 boundaries"))
    degree == 1 && return vertex_boundary_matrix(complex.lattice, links(complex))
    rows, columns, values = Int[], Int[], Int[]
    for (face, indices) in pairs(plaquettes(complex)), index in indices
        push!(rows, abs(index))
        push!(columns, face)
        push!(values, sign(index))
    end
    matrix = SparseArrays.sparse(rows, columns, values, length(links(complex)),
                                 length(plaquettes(complex)))
    return SparseArrays.dropzeros!(matrix)
end
