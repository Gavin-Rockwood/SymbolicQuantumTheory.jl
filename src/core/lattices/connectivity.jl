"""
    Lattice(n; periodic=false)
    Lattice((nx, ny, ...); periodic=false)
    Lattice(n, edges)

An undirected lattice on the sites `1:n`. The first two forms join
nearest neighbors on a chain or rectangular lattice. Linear site labels
vary fastest along the first axis. Periodic boundaries add bonds between
opposite ends of each axis, with distinct sites and no repeated bonds.

The third form takes explicit pairs of site labels. Duplicate and
reversed pairs describe the same bond. Self-loops are invalid. Lattices
with the same sites and bonds compare equal regardless of construction.
"""
struct Lattice
    site_count::Int
    edges::Tuple{Vararg{Tuple{Int,Int}}}

    function Lattice(site_count::Int, edges::Tuple{Vararg{Tuple{Int,Int}}}, ::Val{:canonical})
        return new(site_count, edges)
    end
end

function lattice_extent(value)
    value isa Integer && !(value isa Bool) && 0 <= value <= typemax(Int) ||
        throw(ArgumentError("lattice extents must be nonnegative integers representable as Int"))
    return Int(value)
end

function lattice_site_count(extents)
    isempty(extents) && throw(ArgumentError("a rectangular lattice needs at least one axis"))
    any(iszero, extents) && return 0
    count = 1
    for extent in extents
        count <= div(typemax(Int), extent) ||
            throw(ArgumentError("the lattice site count exceeds typemax(Int)"))
        count *= extent
    end
    return count
end

Lattice(n::Integer; periodic::Bool=false) = Lattice((n,); periodic)

function Lattice(dims::Tuple; periodic::Bool=false)
    extents = map(lattice_extent, dims)
    count = lattice_site_count(extents)
    count == 0 && return Lattice(0, (), Val(:canonical))

    edges = Tuple{Int,Int}[]
    stride = 1
    for extent in extents
        if extent > 1
            for site in 1:count
                coordinate = mod(div(site - 1, stride), extent)
                if coordinate < extent - 1
                    push!(edges, (site, site + stride))
                elseif periodic && extent > 2
                    push!(edges, (site - (extent - 1) * stride, site))
                end
            end
        end
        stride *= extent
    end
    return Lattice(count, Tuple(sort!(edges)), Val(:canonical))
end

function lattice_bond(edge, count)
    edge isa Union{Pair,Tuple,AbstractVector} && length(edge) == 2 ||
        throw(ArgumentError("each lattice bond must contain two site labels"))
    a, b = map(lattice_extent, (first(edge), last(edge)))
    1 <= a <= count && 1 <= b <= count ||
        throw(ArgumentError("lattice bond endpoints must lie in 1:$count"))
    a != b || throw(ArgumentError("lattice bonds must join distinct sites"))
    return minmax(a, b)
end

function Lattice(n::Integer, edges)
    count = lattice_extent(n)
    applicable(iterate, edges) || throw(ArgumentError("lattice bonds must be iterable"))
    ordered = Tuple{Int,Int}[lattice_bond(edge, count) for edge in edges]
    return Lattice(count, Tuple(sort!(unique!(ordered))), Val(:canonical))
end

Base.length(lattice::Lattice) = lattice.site_count

"""Return the linear site labels `1:length(lattice)`."""
sites(lattice::Lattice) = 1:length(lattice)

"""Return the bonds as sorted pairs `(i, j)` with `i < j`."""
bonds(lattice::Lattice) = lattice.edges

Base.:(==)(left::Lattice, right::Lattice) =
    length(left) == length(right) && bonds(left) == bonds(right)
Base.isequal(left::Lattice, right::Lattice) = left == right
Base.hash(lattice::Lattice, seed::UInt) = hash((length(lattice), bonds(lattice)), hash(Lattice, seed))
