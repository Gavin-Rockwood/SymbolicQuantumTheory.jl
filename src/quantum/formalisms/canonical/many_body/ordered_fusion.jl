struct OrderedFusionSector{O,C,A,P,T}
    order::NTuple{3,Symbol}
    total::Symbol
    vacuum::Symbol
    orders::O
    charges::C
    _algebras::A
    _paths::P
    _tables::T
end

function ordered_fusion_index(model::OrderedFusionSector, order)
    index = findfirst(isequal(order), model.orders)
    index === nothing && throw(ArgumentError("the ordering is outside this fusion sector"))
    return index
end

function Base.getindex(model::OrderedFusionSector, order::NTuple{3,Symbol})
    index = ordered_fusion_index(model, order)
    algebra = getfield(model, :_algebras)[index]
    paths = getfield(model, :_paths)[index]
    F = fusion_table_matrix(getfield(model, :_tables).recouplings[index])
    return (; order, algebra.space, algebra.left, algebra.right, left_paths=paths.left, right_paths=paths.right, F)
end

adjacent_fusion_order(order, i) =
    Base.setindex(Base.setindex(order, order[i+1], i), order[i], i + 1)

function check_ordered_fusion_tables(F, R)
    for (key, block) in F
        key isa NTuple{4,Symbol} && block isa AbstractMatrix && all(fusion_scalar, block) ||
            throw(ArgumentError("F must map (a, b, c, d) keys to finite numerical matrices"))
    end
    for (key, block) in R
        key isa NTuple{3,Symbol} &&
            (fusion_scalar(block) || block isa AbstractMatrix && all(fusion_scalar, block)) ||
            throw(ArgumentError("R must map (a, b, channel) keys to finite numerical scalars or matrices"))
    end
    return nothing
end

function ordered_fusion_local_exchange(::Type{T}, row_paths, col_paths, a, b, R, multiplicity) where {T}
    channels = Set(first.(col_paths))
    issetequal(channels, first.(row_paths)) ||
        throw(ArgumentError("exchanging $a and $b must preserve the available fusion channels"))
    blocks = Dict{Symbol,Any}()
    for channel in channels
        m = multiplicity(a, b, channel)
        m == multiplicity(b, a, channel) ||
            throw(ArgumentError("exchanging $a and $b must preserve multiplicity in channel $channel"))
        key = (a, b, channel)
        haskey(R, key) || throw(ArgumentError("missing oriented R block for $key"))
        block = R[key]
        block isa Number || size(block) == (m, m) ||
            throw(DimensionMismatch("the oriented R block for $key must match the pair multiplicity"))
        blocks[channel] = block
    end
    result = zeros(T, length(row_paths), length(col_paths))
    for (row, (c, μ, ν)) in pairs(row_paths), (col, (d, μ_in, ν_in)) in pairs(col_paths)
        c === d && ν == ν_in || continue
        block = blocks[c]
        if block isa Number
            μ == μ_in && (result[row, col] = block)
        else
            result[row, col] = block[μ, μ_in]
        end
    end
    return result
end

function ordered_fusion_exchange_matrices(::Type{T}, source, target, slot, orders, paths, frames,
                                          R, multiplicity, tolerance) where {T}
    a, b = orders[source][slot], orders[source][slot+1]
    basis = slot == 1 ? :left : :right
    local_matrix = ordered_fusion_local_exchange(T, getproperty(paths[target], basis),
                                                   getproperty(paths[source], basis), a, b, R, multiplicity)
    isapprox(local_matrix' * local_matrix, LinearAlgebra.I; atol=tolerance, rtol=0) ||
        throw(ArgumentError("the oriented R blocks for ($a, $b) must be unitary in this sector"))
    if slot == 1
        return (; left=local_matrix, right=frames[target]' * local_matrix * frames[source])
    end
    return (; left=frames[target] * local_matrix * frames[source]', right=local_matrix)
end

function ordered_fusion_word(operators, destinations, start, word)
    slot = first(word)
    matrix = operators[start][slot].left
    current = destinations[start][slot]
    for slot in Base.tail(word)
        matrix = operators[current][slot].left * matrix
        current = destinations[current][slot]
    end
    return current, matrix
end

function ordered_fusion_tables(orders, total, charges, F, R, multiplicity, max_paths, atol)
    check_ordered_fusion_tables(F, R)
    entries = Iterators.flatten((block isa Number ? (block,) : block for block in values(R)))
    coefficients = Iterators.flatten((Iterators.flatten(values(F)), entries))
    precision = fusion_precision(coefficients)
    T = Complex{precision}
    # Read only dimensions present in this permutation orbit.
    local_sizes = map(orders) do order
        key = (order..., total)
        haskey(F, key) || throw(ArgumentError("missing local F block for $key"))
        return size(F[key], 1)
    end
    tolerance = fusion_tolerance(atol, coefficients, precision, maximum(local_sizes))
    blocks = map(orders) do order
        checked_fusion_move(T, (order..., total), F, charges, multiplicity, tolerance; max_paths)
    end
    n = size(first(blocks).matrix, 1)
    n > 0 && all(block -> size(block.matrix, 1) == n, blocks) ||
        throw(DimensionMismatch("all three-charge orderings must have the same positive dimension"))
    label_order(labels) = Tuple(sort!(collect(keys(labels)); by=label -> labels[label]))
    paths = map(block -> (; left=label_order(block.rows), right=label_order(block.cols)), blocks)
    frames = map(block -> block.matrix, blocks)
    destinations = map(order -> ntuple(i -> findfirst(isequal(adjacent_fusion_order(order, i)), orders), 2),
                       orders)
    operators = ntuple(length(orders)) do source
        ntuple(2) do i
            ordered_fusion_exchange_matrices(T, source, destinations[source][i], i, orders, paths,
                                             frames, R, multiplicity, tolerance)
        end
    end
    for start in eachindex(orders)
        left_target, left_word = ordered_fusion_word(operators, destinations, start, (1, 2, 1))
        right_target, right_word = ordered_fusion_word(operators, destinations, start, (2, 1, 2))
        left_target == right_target && isapprox(left_word, right_word; atol=tolerance, rtol=0) ||
            throw(ArgumentError("F and R violate the oriented braid relation from $(orders[start])"))
    end
    exchanges = map(order -> map(matrix -> map(fusion_table, matrix), order), operators)
    return paths, (; recouplings=map(fusion_table, frames), exchanges, destinations)
end

function build_ordered_fusion_sector(name, order, total, vacuum, orders, charges, paths, tables)
    algebras = map(orders, paths) do external, labels
        label = Property(:fusion_sector, 3, external, total, vacuum)
        space = HilbertSpace(Symbol(name, "[", join(external, ","), "]"); dimension=length(labels.left),
                             properties=(label,))
        left = fusion_basis(space, :left, labels.left; declaration=:OrderedFusionSector)
        right = fusion_basis(space, :right, labels.right; declaration=:OrderedFusionSector)
        return QAlgebra(space; families=(; left, right),
                        actions=(basis_rules(space, left, ())..., basis_rules(space, right, ())...))
    end
    return OrderedFusionSector(order, total, vacuum, orders, charges, algebras, paths, tables)
end

"""
    OrderedFusionSector(name::Symbol, order::NTuple{3,Symbol}, total::Symbol;
                       vacuum::Symbol, fusion, F, R, charges=nothing,
                       max_paths=64, atol=nothing)

Represent three ordered external charges and their distinct permutations at
fixed total charge. Use `model[order]` to get a space, its two basis families,
their ordered path labels, and the numerical right-to-left recoupling `F`.
Both families take a label (channel, μ, ν), with μ at the pair vertex and ν
at the root. Distinct orderings have distinct Hilbert spaces.

Supply fusion multiplicities, local F blocks, and the optional charge order
as in [`FusionTreeSector`](@ref). The keys `R[(a,b,c)]` give positive exchanges
from pair (a,b) to pair (b,a) in channel c. A scalar acts as a phase times the
identity. A matrix takes the source pair multiplicity coordinates to the target
ones and preserves the root index. Supply both orientations if they occur.
`max_paths` caps the dimension of each ordering before its paths are enumerated.

The model checks local unitarity and the braid relation between the same
ordered endpoints, using numerical tolerances. Call the model with a fresh
name to reuse its checked data on independent spaces.
"""
function OrderedFusionSector(name::Symbol, order::NTuple{3,Symbol}, total::Symbol;
                             vacuum::Symbol, fusion::AbstractDict, F::AbstractDict, R::AbstractDict,
                             charges=nothing, max_paths=64, atol=nothing)
    check_fusion_data(fusion, vacuum)
    max_paths isa Integer && !(max_paths isa Bool) && 0 < max_paths <= typemax(Int) ||
        throw(ArgumentError("max_paths must be a positive machine-sized integer"))
    a, b, c = order
    orders = Tuple(unique(((a,b,c), (a,c,b), (b,a,c), (b,c,a), (c,a,b), (c,b,a))))
    charges = fusion_tree_charges(fusion, vacuum, order, total, charges)
    multiplicity(x, y, z) = fusion_multiplicity(fusion, vacuum, x, y, z)
    paths, tables = ordered_fusion_tables(orders, total, charges, F, R, multiplicity, max_paths, atol)
    return build_ordered_fusion_sector(name, order, total, vacuum, orders, charges, paths, tables)
end

function (model::OrderedFusionSector)(name::Symbol)
    return build_ordered_fusion_sector(name, model.order, model.total, model.vacuum, model.orders,
                                       model.charges, getfield(model, :_paths), getfield(model, :_tables))
end

"""
    fusion_exchange(model::OrderedFusionSector, order, i; inverse=false, basis=:left)

Return a canonical map from the supplied source ordering to the ordering
with adjacent slots i and i + 1 swapped. The rightmost map in a product acts
first. For `inverse=true`, use the adjoint of the positive exchange whose
target is the supplied ordering. Opposite ordered positive exchanges use
their own R blocks.

The map is written in the indicated `:left` or `:right` family at both
ends. Use the numerical recoupling matrices to convert between pairings.
"""
function fusion_exchange(model::OrderedFusionSector, order::NTuple{3,Symbol}, i::Integer;
                         inverse::Bool=false, basis::Symbol=:left)
    !(i isa Bool) && 1 <= i <= 2 || throw(ArgumentError("exchange slot must be 1 or 2"))
    basis in (:left, :right) || throw(ArgumentError("exchange basis must be :left or :right"))
    source = ordered_fusion_index(model, order)
    tables = getfield(model, :_tables)
    target = tables.destinations[source][i]
    inverse && return fusion_exchange(model, model.orders[target], i; basis)'
    data = getproperty(tables.exchanges[source][i], basis)
    algebras = getfield(model, :_algebras)
    paths = getfield(model, :_paths)
    source_basis, target_basis = getproperty(algebras[source], basis), getproperty(algebras[target], basis)
    bras = map(label -> source_basis(label...)', getproperty(paths[source], basis))
    kets = map(label -> target_basis(label...), getproperty(paths[target], basis))
    terms = [data[row][col] * kets[row] * bras[col] for row in eachindex(kets), col in eachindex(bras)
             if !iszero(data[row][col])]
    isempty(terms) && return 0 * (first(kets) * first(bras))
    return sum(terms)
end
