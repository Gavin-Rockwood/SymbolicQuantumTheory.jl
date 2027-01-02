lattice_sequence(value) = value isa Union{Tuple,AbstractVector}

"""
    LatticeLink(source, target, shift=())

An oriented link from a site to an image of another site. The integer
shift tuple gives one image index per period of the geometry. Reversing
a link swaps its endpoints and negates its shift.
"""
struct LatticeLink
    source::Int
    target::Int
    shift::Tuple{Vararg{Int}}

    function LatticeLink(source, target, shift=())
        i, j = map(lattice_extent, (source, target))
        i > 0 && j > 0 || throw(ArgumentError("link endpoints must be positive site labels"))
        lattice_sequence(shift) || throw(ArgumentError("a link shift must be a tuple or vector of integers"))
        indices = map(Tuple(shift)) do index
            index isa Integer && !(index isa Bool) && -typemax(Int) <= index <= typemax(Int) ||
                throw(ArgumentError("link shifts must be integers reversible in Int"))
            return Int(index)
        end
        (i != j || any(!iszero, indices)) ||
            throw(ArgumentError("a self-link must lead to a nonzero image"))
        return new(i, j, indices)
    end
end

Base.reverse(link::LatticeLink) = LatticeLink(link.target, link.source, map(-, link.shift))
Base.isequal(a::LatticeLink, b::LatticeLink) =
    a.source == b.source && a.target == b.target && a.shift == b.shift
Base.:(==)(a::LatticeLink, b::LatticeLink) = isequal(a, b)
Base.hash(link::LatticeLink, seed::UInt) = hash((link.source, link.target, link.shift), seed)

struct LatticeGeometry{C,P,L}
    lattice::Lattice
    coordinates::C
    periods::P
    _links::L

    function LatticeGeometry(lattice::Lattice, coordinates::Tuple, periods::Tuple, links::Tuple, ::Val{:checked})
        return new{typeof(coordinates),typeof(periods),typeof(links)}(lattice, coordinates, periods, links)
    end
end

Base.length(geometry::LatticeGeometry) = length(geometry.lattice)
Base.getindex(geometry::LatticeGeometry, site::Integer) = geometry.coordinates[site]
sites(geometry::LatticeGeometry) = sites(geometry.lattice)
bonds(geometry::LatticeGeometry) = bonds(geometry.lattice)

"""Return the ordered tuple of oriented links of an embedded lattice."""
links(geometry::LatticeGeometry) = geometry._links

function lattice_coordinate(value)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("lattice coordinates and periods must contain real scalars"))
    raw = scalar_raw(value)
    if raw isa Real
        isfinite(raw) || throw(ArgumentError("lattice coordinates and periods must be finite"))
        return isbits(raw) ? raw : deepcopy(raw)
    end
    value isa Symbolics.Num && belongs(value, RealField()) ||
        throw(ArgumentError("lattice coordinates and periods must contain real scalars"))
    return value
end

function lattice_vector(value)
    components = lattice_sequence(value) ? Tuple(value) : (value,)
    isempty(components) && throw(ArgumentError("lattice vectors need at least one component"))
    return map(lattice_coordinate, components)
end

geometry_link(link::LatticeLink) = link

function geometry_link(link)
    lattice_sequence(link) && length(link) in (2, 3) ||
        throw(ArgumentError("a link must supply source, target, and an optional image shift"))
    return LatticeLink(link...)
end

function check_geometry_link(link, site_count, period_count)
    max(link.source, link.target) <= site_count ||
        throw(ArgumentError("link endpoints must lie in 1:$site_count"))
    length(link.shift) == period_count ||
        throw(ArgumentError("each link must give one shift index per period"))
    return nothing
end

function declared_lattice_links(lattice, requested)
    requested === nothing && return map(bond -> LatticeLink(bond...), bonds(lattice))
    lattice_sequence(requested) || throw(ArgumentError("links must be a tuple or vector"))
    return map(geometry_link, Tuple(requested))
end

function check_lattice_links(lattice, ordered, period_count)
    connectivity = Set(bonds(lattice))
    covered = Set{Tuple{Int,Int}}()
    seen = Set{LatticeLink}()
    for link in ordered
        check_geometry_link(link, length(lattice), period_count)
        (link in seen || reverse(link) in seen) &&
            throw(ArgumentError("a physical link can be listed only once, in either orientation"))
        push!(seen, link)
        link.source == link.target && continue
        bond = minmax(link.source, link.target)
        bond in connectivity || throw(ArgumentError("a link must project to a lattice bond"))
        push!(covered, bond)
    end
    covered == connectivity || throw(ArgumentError("each lattice bond needs at least one link"))
    return ordered
end

"""
    LatticeGeometry(lattice, coordinates; periods=(), links=nothing)

Embed a finite lattice with one coordinate vector per site. Scalars are
accepted as one-dimensional vectors. Read a site's coordinates with
geometry[site]. Periods specify cell translations in the same coordinate
system as the site positions.

With no periods the default links follow the stored bond order. Supply
explicit image links when periods are present. Each link gives one
integer shift per period. Distinct images of a bond may both be listed,
as may a self-link with nonzero image translation. Each physical link is
listed once in the chosen orientation. The site labels and undirected
bonds are inherited from the lattice.
"""
function LatticeGeometry(lattice::Lattice, coordinates; periods=(), links=nothing)
    lattice_sequence(coordinates) && length(coordinates) == length(lattice) ||
        throw(ArgumentError("provide one coordinate vector per lattice site"))
    lattice_sequence(periods) || throw(ArgumentError("periods must be a tuple or vector of translations"))
    positions = map(lattice_vector, Tuple(coordinates))
    translations = map(lattice_vector, Tuple(periods))
    vectors = isempty(positions) ? translations : positions
    dimension = isempty(vectors) ? 0 : length(first(vectors))
    all(vector -> length(vector) == dimension, positions) &&
        all(vector -> length(vector) == dimension, translations) ||
        throw(ArgumentError("all lattice vectors must have the same dimension"))
    all(vector -> any(!iszero, vector), translations) ||
        throw(ArgumentError("a period must be a nonzero translation"))
    links === nothing && !isempty(translations) &&
        throw(ArgumentError("a periodic embedding requires explicit image links"))
    oriented = declared_lattice_links(lattice, links)
    links === nothing || check_lattice_links(lattice, oriented, length(translations))
    result = LatticeGeometry(lattice, positions, translations, oriented, Val(:checked))
    for link in oriented
        link.source == link.target && all(iszero, displacement(result, link)) &&
            throw(ArgumentError("a self-link must have a nonzero image translation"))
    end
    return result
end

lattice_exact_coordinate(value) = value isa Union{Integer,Rational}

lattice_narrow_coordinate(value) = value
lattice_narrow_coordinate(value::BigInt) = typemin(Int) <= value <= typemax(Int) ? Int(value) : value
function lattice_narrow_coordinate(value::Rational{BigInt})
    return lattice_narrow_coordinate(numerator(value)) // lattice_narrow_coordinate(denominator(value))
end

"""
    displacement(geometry, link)

Return the coordinate tuple from the source to the target image. This is
target minus source plus the integer-weighted cell translations. The
caller supplies the image explicitly.
"""
function displacement(geometry::LatticeGeometry, link::LatticeLink)
    check_geometry_link(link, length(geometry), length(geometry.periods))
    return lattice_image_displacement(geometry, link.source, link.target, link.shift)
end

function lattice_image_displacement(geometry, start, stop, image_shift)
    periods = geometry.periods
    source, target = geometry[start], geometry[stop]
    period_indices = eachindex(periods)
    return ntuple(length(source)) do axis
        exact = lattice_exact_coordinate(source[axis]) && lattice_exact_coordinate(target[axis]) &&
                all(i -> iszero(image_shift[i]) || lattice_exact_coordinate(periods[i][axis]), period_indices)
        result = exact ? big(target[axis]) - big(source[axis]) : target[axis] - source[axis]
        for i in period_indices
            shift = image_shift[i]
            iszero(shift) && continue
            period = periods[i][axis]
            result += shift * (exact ? big(period) : period)
        end
        return lattice_narrow_coordinate(result)
    end
end

"""Return the Euclidean length of the specified image link."""
function bond_length(geometry::LatticeGeometry, link::LatticeLink)
    difference = displacement(geometry, link)
    if all(lattice_exact_coordinate, difference)
        squared = lattice_narrow_coordinate(sum(value -> abs2(big(value)), difference))
        return exact_scalar_call(sqrt, squared)
    elseif all(value -> value isa Real && !(value isa Symbolics.Num), difference) &&
           any(value -> value isa AbstractFloat, difference)
        return hypot(difference...)
    end
    return exact_scalar_call(sqrt, sum(value -> value^2, difference))
end
