struct FusionSector{A,C,L,R,D}
    algebra::A
    charge::Symbol
    total::Symbol
    vacuum::Symbol
    channels::C
    left_paths::L
    right_paths::R
    _tables::D
end

function Base.getproperty(sector::FusionSector, name::Symbol)
    name in (:space, :left, :right, :B) && return getproperty(getfield(sector, :algebra), name)
    if name === :F
        data = getfield(sector, :_tables).F
        return [data[row][col] for row in eachindex(data), col in eachindex(data)]
    end
    return getfield(sector, name)
end

function Base.propertynames(::FusionSector, private::Bool=false)
    names = (:algebra, :space, :charge, :total, :vacuum, :channels,
             :left_paths, :right_paths, :left, :right, :B, :F)
    return private ? (names..., :_tables) : names
end

function check_fusion_data(fusion, vacuum)
    for (key, value) in fusion
        key isa NTuple{3,Symbol} && value isa Integer && !(value isa Bool) && value >= 0 ||
            throw(ArgumentError("fusion multiplicities need (a, b, c) symbol keys and nonnegative integer values"))
        a, b, c = key
        if a === vacuum || b === vacuum
            value == Int(c === (a === vacuum ? b : a)) ||
                throw(ArgumentError("fusion multiplicities must respect the vacuum"))
        end
    end
    return nothing
end

fusion_multiplicity(fusion, vacuum, a, b, c) =
    a === vacuum ? Int(b === c) : b === vacuum ? Int(a === c) : get(fusion, (a, b, c), 0)

function fusion_sector_counts(fusion, charge, total, vacuum, channels)
    check_fusion_data(fusion, vacuum)
    multiplicity(a, b, c) = fusion_multiplicity(fusion, vacuum, a, b, c)
    channels isa Union{Tuple,AbstractVector} && !isempty(channels) &&
        all(channel -> channel isa Symbol, channels) && allunique(channels) ||
        throw(ArgumentError("channels must be a nonempty ordered list of distinct charge symbols"))
    outcomes = Set{Symbol}(c for ((a, b, c), count) in fusion if a === charge && b === charge && count > 0)
    charge === vacuum && push!(outcomes, vacuum)
    allowed = Dict{Symbol,Tuple{Integer,Integer}}()
    for c in outcomes
        first_pair = multiplicity(charge, charge, c)
        left = multiplicity(c, charge, total)
        right = multiplicity(charge, c, total)
        left == right || throw(ArgumentError("the two pairings need the same multiplicities per channel"))
        iszero(left) && continue
        allowed[c] = (first_pair, left)
    end
    Set(channels) == Set(keys(allowed)) ||
        throw(ArgumentError("channels must list all and only the allowed intermediate charges"))
    return map(channel -> allowed[channel], Tuple(channels))
end

function fusion_path_label(path)
    return path isa Tuple && length(path) == 3 && first(path) isa Symbol &&
           all(i -> i isa Integer && !(i isa Bool), Base.tail(path))
end

normalize_fusion_path(path) = (first(path), Int(path[2]), Int(path[3]))

function fusion_path_order(requested, expected)
    requested === nothing && return expected
    requested isa Union{Tuple,AbstractVector} && length(requested) == length(expected) &&
        all(fusion_path_label, requested) ||
        throw(ArgumentError("a path order must list (channel, first vertex, second vertex) triples"))
    issetequal(requested, expected) ||
        throw(ArgumentError("a path order must list each allowed path exactly once"))
    return map(normalize_fusion_path, Tuple(requested))
end

fusion_scalar(value) = value isa Number && is_concrete_scalar(value) && isfinite(value)

function fusion_exchange_blocks(R::AbstractVector, channels, counts)
    length(R) == length(channels) ||
        throw(DimensionMismatch("R must contain one exchange weight for each channel"))
    all(fusion_scalar, R) || throw(ArgumentError("R requires finite concrete numerical coefficients"))
    return Dict(zip(channels, R))
end

function fusion_exchange_blocks(R::AbstractDict, channels, counts)
    issetequal(keys(R), channels) ||
        throw(ArgumentError("R must supply exactly one block for each channel"))
    for (channel, (multiplicity, _)) in zip(channels, counts)
        block = R[channel]
        block isa AbstractMatrix || throw(ArgumentError("each R block must be a matrix"))
        size(block) == (multiplicity, multiplicity) ||
            throw(DimensionMismatch("the R block for $channel must act on its first fusion vertex"))
        all(fusion_scalar, block) || throw(ArgumentError("R requires finite concrete numerical coefficients"))
    end
    return R
end

function fusion_exchange_matrix(::Type{T}, blocks, paths) where {T}
    result = zeros(T, length(paths), length(paths))
    for (column, (channel, source, spectator)) in pairs(paths)
        block = blocks[channel]
        for (row, (target_channel, target, target_spectator)) in pairs(paths)
            channel === target_channel && spectator == target_spectator || continue
            if block isa Number
                source == target && (result[row, column] = block)
            else
                result[row, column] = block[target, source]
            end
        end
    end
    return result
end

function fusion_precision(coefficients)
    T = mapreduce(value -> typeof(float(scalar_raw(real(value)))), promote_type, coefficients; init=Float32)
    isbitstype(T) && T <: AbstractFloat ||
        throw(ArgumentError("the numerical fusion sector requires machine floating-point coefficients"))
    return T
end

function fusion_tolerance(atol, coefficients, ::Type{T}, n) where {T}
    input_epsilon = mapreduce(max, coefficients; init=eps(T)) do value
        component = scalar_raw(real(value))
        component isa AbstractFloat ? eps(typeof(component)) : eps(T)
    end
    # A large low-precision table must still distinguish a unit vector from zero.
    tolerance = atol === nothing ? min(32n * input_epsilon, 1/16) : atol
    tolerance isa Real && !(tolerance isa Bool) && is_concrete_scalar(tolerance) &&
        isfinite(tolerance) && tolerance >= 0 ||
        throw(ArgumentError("atol must be a finite nonnegative real number"))
    return tolerance
end

function fusion_matrices(F, blocks, left_paths, right_paths, atol)
    entries = Iterators.flatten((block isa Number ? (block,) : block for block in values(blocks)))
    coefficients = Iterators.flatten((F, entries))
    all(fusion_scalar, F) || throw(ArgumentError("F requires finite concrete numerical coefficients"))
    T = fusion_precision(coefficients)
    f = Matrix{Complex{T}}(F)
    left_r = fusion_exchange_matrix(Complex{T}, blocks, left_paths)
    right_r = fusion_exchange_matrix(Complex{T}, blocks, right_paths)
    tolerance = fusion_tolerance(atol, coefficients, T, length(left_paths))
    unit = LinearAlgebra.I
    isapprox(f' * f, unit; atol=tolerance, rtol=0) ||
        throw(ArgumentError("F must be unitary to the stated tolerance"))
    isapprox(left_r' * left_r, unit; atol=tolerance, rtol=0) ||
        throw(ArgumentError("R must be unitary to the stated tolerance"))
    left_exchange = f * right_r * f'
    isapprox(left_r * left_exchange * left_r, left_exchange * left_r * left_exchange;
             atol=tolerance, rtol=0) ||
        throw(ArgumentError("F and R do not realize the three-strand braid relation in this sector"))
    return f, left_r, right_r, left_exchange, f' * left_r * f
end

function fusion_basis(space, name, channels::Tuple{Symbol,Vararg{Symbol}})
    reference = BasisFamilyReference((:SymbolicQuantumTheory,), :FusionSector, name,
                                     ((:value, basis_domain_key(channels)),))
    check = channel -> check_family_label(space, :channel, channels, channel)
    return DeclaredBasisFamily(check, reference, space; index_domains=(; channel=channels))
end

struct FusionPathCheck{P}
    paths::P
end

function (check::FusionPathCheck)(labels...)
    all(label -> label isa Symbol || label isa Integer && !(label isa Bool), labels) &&
        any(isequal(labels), check.paths) ||
        throw(ArgumentError("the label does not identify an allowed fusion path"))
    return nothing
end

declared_family_labels(::FusionPathCheck, labels) =
    map(label -> label isa Integer ? Int(label) : label, labels)

finite_basis_indices(family::DeclaredBasisFamily{<:FusionPathCheck}) = family.check_labels.paths

# The default is an already ordered list of paths rather than Cartesian axes.
default_matrix_axes(family::DeclaredBasisFamily{<:FusionPathCheck}) =
    (; labels=finite_basis_indices(family))

default_matrix_labels(::DeclaredBasisFamily{<:FusionPathCheck}, layout) = layout.labels

function fusion_basis(space, name, paths; declaration=:FusionSector)
    channels = Tuple(unique(first.(paths)))
    first_vertex(c) = Tuple(unique(path[2] for path in paths if path[1] === c))
    second_vertex(c, i) = Tuple(path[3] for path in paths if path[1] === c && path[2] == i)
    domains = (; channel=channels, first_vertex, second_vertex)
    schema = ((:value, basis_domain_key(channels)), (:fusion_paths, paths), (:fusion_vertex,))
    reference = BasisFamilyReference((:SymbolicQuantumTheory,), declaration, name, schema)
    return DeclaredBasisFamily(FusionPathCheck(paths), reference, space; index_domains=domains)
end

fusion_table(matrix) = Tuple(Tuple(matrix[row, :]) for row in axes(matrix, 1))

fusion_adjoint_table(data) =
    ntuple(row -> ntuple(col -> conj(data[col][row]), length(data)), length(data))

function fusion_basis_action(family, order, data)
    labels = map(label -> label isa Symbol ? (label,) : label, order)
    return function (indices...)
        column = findfirst(isequal(indices), labels)
        return sum(data[row][column] * family(labels[row]...) for row in eachindex(labels))
    end
end

"""
    FusionSector(name::Symbol, charge::Symbol, total::Symbol;
                 vacuum::Symbol, fusion, channels, F, R,
                 left_paths=nothing, right_paths=nothing, atol=nothing)

Represent three identical charges with a fixed total charge on one Hilbert
space. Supply nonnegative integer fusion multiplicities keyed by (a, b, c).
Omitted entries are forbidden except for the vacuum neutrality rule. Supply
all allowed intermediate charges in the default channel order. Both pairings must have
the same path multiplicities per channel. A path is (channel, μ, ν), where
μ labels the first fusion vertex and ν labels the fusion to total charge.
The default order uses channels, then μ, then ν. Supply left_paths and
right_paths to specify different orders of those triples for either pairing.

Call sector.left(c) or sector.right(c) to select a basis state by intermediate
charge when the paths have multiplicity one. Otherwise call sector.left(c, μ, ν)
or sector.right(c, μ, ν). The two bases fuse the left and right pairs first,
respectively. The sector exposes its basis orders as left_paths and right_paths,
using charge symbols for multiplicity-one sectors and triples otherwise.
The numerical matrix sector.F takes right coordinates to left coordinates.
Multiply by its adjoint to go the other way. A vector R gives one diagonal
weight per channel, independent of path order. A dictionary R gives a square
matrix per channel acting on μ and preserving ν. In the left basis sector.B[1]
applies its exchange blocks to the first pair. To apply sector.B[2], convert
to right coordinates, apply the same blocks there, and return to the left
coordinates. The reverse exchanges act by the adjoint matrices.

The supplied data are converted to machine floating point. The constructor
checks unitarity and the three-strand braid relation to a numerical tolerance
in this sector. Use the F matrix for numerical recoupling. Exact overlap
declarations and exact braid rewrite laws are separate from these checks.
Call the sector with a fresh name to reuse its data on an independent space.
"""
function FusionSector(name::Symbol, charge::Symbol, total::Symbol; vacuum::Symbol,
                      fusion::AbstractDict, channels, F::AbstractMatrix,
                      R::Union{AbstractVector,AbstractDict}, left_paths=nothing,
                      right_paths=nothing, atol=nothing)
    counts = fusion_sector_counts(fusion, charge, total, vacuum, channels)
    channels = Tuple(channels)
    dimension = sum(((big(m) * n) for (m, n) in counts); init=big(0))
    size(F) == (dimension, dimension) ||
        throw(DimensionMismatch("F must be square on the allowed fusion paths"))
    expected = Tuple((channel, μ, ν) for (channel, (m, n)) in zip(channels, counts)
                     for μ in 1:Int(m) for ν in 1:Int(n))
    left = fusion_path_order(left_paths, expected)
    right = fusion_path_order(right_paths, expected)
    blocks = fusion_exchange_blocks(R, channels, counts)
    f, left_r, right_r, left_exchange, right_exchange = fusion_matrices(F, blocks, left, right, atol)
    tables = (; F=fusion_table(f), left_r=fusion_table(left_r), right_r=fusion_table(right_r),
               left_exchange=fusion_table(left_exchange), right_exchange=fusion_table(right_exchange))
    if all(==((1, 1)), counts)
        left = map(first, left)
        right = map(first, right)
    end
    return build_fusion_sector(name, charge, total, vacuum, channels, left, right, tables)
end

function (sector::FusionSector)(name::Symbol)
    return build_fusion_sector(name, sector.charge, sector.total, sector.vacuum,
                               sector.channels, sector.left_paths, sector.right_paths, getfield(sector, :_tables))
end

function build_fusion_sector(name, charge, total, vacuum, channels, left_order, right_order, tables)
    label = Property(:fusion_sector, charge, total, vacuum)
    space = HilbertSpace(name; dimension=length(left_order), properties=(label,))
    left, right = fusion_basis(space, :left, left_order), fusion_basis(space, :right, right_order)
    generator = DeclaredOperatorFamily((:SymbolicQuantumTheory,), :FusionSector, :B, (:i,), space, ();
                                       check_indices=ModeSiteCheck(2))
    b1, b2 = generator(1), generator(2)
    actions(family, order, first, second) = basis_rules(space, family,
        ((b1, fusion_basis_action(family, order, first), false),
         (b2, fusion_basis_action(family, order, second), false),
         (b1', fusion_basis_action(family, order, fusion_adjoint_table(first)), false),
         (b2', fusion_basis_action(family, order, fusion_adjoint_table(second)), false)))
    basis_actions = (actions(left, left_order, tables.left_r, tables.left_exchange)...,
                     actions(right, right_order, tables.right_exchange, tables.right_r)...)
    algebra = QAlgebra(space; families=(; left, right), operator_families=(; B=generator), actions=basis_actions)
    return FusionSector(algebra, charge, total, vacuum, channels, left_order, right_order, tables)
end
