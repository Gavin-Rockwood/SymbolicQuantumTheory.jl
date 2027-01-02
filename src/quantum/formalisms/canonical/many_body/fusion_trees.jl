const FOUR_FUSION_BASES = (:left, :inner_left, :inner_right, :right, :pairs)

# A node is (parent, left child, right child), identified by the mask
# of its leaf positions. Internal nodes occur in postorder.
const FOUR_FUSION_TREES = (
    ((3, 1, 2), (7, 3, 4), (15, 7, 8)),
    ((6, 2, 4), (7, 1, 6), (15, 7, 8)),
    ((6, 2, 4), (14, 6, 8), (15, 1, 14)),
    ((12, 4, 8), (14, 2, 12), (15, 1, 14)),
    ((3, 1, 2), (12, 4, 8), (15, 3, 12)),
)

# (left tree, right tree, A, B, C) for an elementary ((A B) C) → (A (B C)).
const FOUR_FUSION_MOVES = ((1, 2, 1, 2, 4), (2, 3, 1, 6, 8), (3, 4, 2, 4, 8),
                           (1, 5, 3, 4, 8), (5, 4, 1, 2, 12))

struct FusionTreeSector{A,C,P,D}
    algebra::A
    charge::Symbol
    total::Symbol
    vacuum::Symbol
    charges::C
    paths::P
    _tables::D
end

function Base.getproperty(sector::FusionTreeSector, name::Symbol)
    (name === :space || name === :B || name in FOUR_FUSION_BASES) &&
        return getproperty(getfield(sector, :algebra), name)
    return getfield(sector, name)
end

function Base.propertynames(::FusionTreeSector, private::Bool=false)
    names = (:algebra, :space, :charge, :total, :vacuum, :charges, :paths, :B, FOUR_FUSION_BASES...)
    return private ? (names..., :_tables) : names
end

function fusion_tree_charges(fusion, vacuum, external, total, order)
    available = Set((vacuum, external..., total))
    for key in keys(fusion)
        union!(available, key)
    end
    order === nothing && return Tuple(sort!(collect(available)))
    order isa Union{Tuple,AbstractVector} && all(x -> x isa Symbol, order) &&
        allunique(order) && issetequal(order, available) ||
        throw(ArgumentError("charges must list each charge in the fusion rules and sector exactly once"))
    return Tuple(order)
end

function four_fusion_paths(tree, charges, charge, total, multiplicity, max_paths)
    paths = Tuple{Symbol,Symbol,Int,Int,Int}[]
    first_node, second_node = first.(tree[1:2])
    for a in charges, b in charges
        node_charge(node) = node == first_node ? a : node == second_node ? b : charge
        counts = ntuple(3) do i
            _, left, right = tree[i]
            outcome = i == 1 ? a : i == 2 ? b : total
            return multiplicity(node_charge(left), node_charge(right), outcome)
        end
        any(iszero, counts) && continue
        prod(big, counts) <= max_paths - length(paths) ||
            throw(ArgumentError("the fusion tree exceeds max_paths=$max_paths"))
        for μ in 1:Int(counts[1]), ν in 1:Int(counts[2]), ρ in 1:Int(counts[3])
            push!(paths, (a, b, μ, ν, ρ))
        end
    end
    return Tuple(paths)
end

function four_fusion_vertices(tree, path, charge, total)
    vertices = Dict{Int,Tuple{Symbol,Int}}(i => (charge, 0) for i in (1, 2, 4, 8))
    vertices[tree[1][1]] = (path[1], path[3])
    vertices[tree[2][1]] = (path[2], path[4])
    vertices[15] = (total, path[5])
    return vertices
end

function fusion_rotate_groups(states, spectators, leaves, root, pair)
    groups = Dict{Tuple,Vector{Tuple{Int,Tuple{Symbol,Int,Int}}}}()
    for (index, state) in pairs(states)
        a, b, c = map(leaf -> first(state[leaf]), leaves)
        d, ν = state[root]
        channel, μ = state[pair]
        tag = (map(node -> state[node], spectators), (a, b, c, d))
        push!(get!(() -> Tuple{Int,Tuple{Symbol,Int,Int}}[], groups, tag),
              (index, (channel, μ, ν)))
    end
    return groups
end

function fusion_local_labels(multiplicities)
    labels = Dict{Tuple{Symbol,Int,Int},Int}()
    for (charge, m, n) in multiplicities
        (iszero(m) || iszero(n)) && continue
        for μ in 1:Int(m), ν in 1:Int(n)
            labels[(charge, μ, ν)] = length(labels) + 1
        end
    end
    return labels
end

function checked_fusion_move(::Type{T}, key, F, charges, multiplicity, tolerance; max_paths=nothing) where {T}
    haskey(F, key) || throw(ArgumentError("missing local F block for $key"))
    a, b, c, d = key
    left = [(x, multiplicity(a, b, x), multiplicity(x, c, d)) for x in charges]
    right = [(x, multiplicity(b, c, x), multiplicity(a, x, d)) for x in charges]
    left_count = sum((big(m) * n for (_, m, n) in left); init=big(0))
    right_count = sum((big(m) * n for (_, m, n) in right); init=big(0))
    if max_paths !== nothing && max(left_count, right_count) > max_paths
        throw(ArgumentError("the fusion tree exceeds max_paths=$max_paths"))
    end
    block = F[key]
    left_count == right_count && size(block) == (left_count, right_count) ||
        throw(DimensionMismatch("the local F block for $key must match its two path bases"))
    matrix = Matrix{T}(block)
    isapprox(matrix' * matrix, LinearAlgebra.I; atol=tolerance, rtol=0) ||
        throw(ArgumentError("the local F block for $key must be unitary to the stated tolerance"))
    return (; matrix, rows=fusion_local_labels(left), cols=fusion_local_labels(right))
end

function lift_fusion_move(::Type{T}, move, states, F, charges, multiplicity, tolerance, cache) where {T}
    i, j, a, b, c = move
    root = a | b | c
    shared = intersect(first.(FOUR_FUSION_TREES[i]), first.(FOUR_FUSION_TREES[j]))
    spectators = Tuple(mask for mask in shared if mask != root)
    rows = fusion_rotate_groups(states[i], spectators, (a, b, c), root, a | b)
    cols = fusion_rotate_groups(states[j], spectators, (a, b, c), root, b | c)
    issetequal(keys(rows), keys(cols)) ||
        throw(ArgumentError("an elementary F move must preserve its spectator vertices"))
    result = zeros(T, length(states[i]), length(states[j]))
    for ((spectator, key), row_group) in rows
        block = get!(cache, key) do
            checked_fusion_move(T, key, F, charges, multiplicity, tolerance)
        end
        col_group = cols[(spectator, key)]
        length(row_group) == length(block.rows) && length(col_group) == length(block.cols) ||
            throw(ArgumentError("an elementary F move must act on complete local path bases"))
        for (row, row_label) in row_group, (col, col_label) in col_group
            result[row, col] = block.matrix[block.rows[row_label], block.cols[col_label]]
        end
    end
    return result
end

function check_four_fusion_tables(F, R)
    for (key, block) in F
        key isa NTuple{4,Symbol} && block isa AbstractMatrix && all(fusion_scalar, block) ||
            throw(ArgumentError("F must map (a, b, c, d) keys to finite numerical matrices"))
    end
    for (key, block) in R
        key isa Symbol && (fusion_scalar(block) || block isa AbstractMatrix && all(fusion_scalar, block)) ||
            throw(ArgumentError("R must map pair charges to finite numerical scalars or matrices"))
    end
    return nothing
end

function four_fusion_exchange(::Type{T}, states, pair, blocks, charge, multiplicity) where {T}
    n = length(states)
    exchanges = Dict{Symbol,Any}()
    for state in states
        channel = first(state[pair])
        haskey(exchanges, channel) && continue
        haskey(blocks, channel) || throw(ArgumentError("missing R block for $channel"))
        block = blocks[channel]
        m = multiplicity(charge, charge, channel)
        block isa Number || size(block) == (m, m) ||
            throw(DimensionMismatch("the R block for $channel must act on its pair fusion vertex"))
        exchanges[channel] = block
    end
    result = zeros(T, n, n)
    for (col, source) in pairs(states), (row, target) in pairs(states)
        channel, μ = source[pair]
        channel_target, μ_target = target[pair]
        channel === channel_target &&
            all(node -> node == pair || source[node] == target[node], keys(source)) ||
            continue
        block = exchanges[channel]
        if block isa Number
            μ == μ_target && (result[row, col] = block)
        else
            result[row, col] = block[μ_target, μ]
        end
    end
    return result
end

function check_four_fusion_braids(braids, tolerance)
    all(B -> isapprox(B' * B, LinearAlgebra.I; atol=tolerance, rtol=0), braids) ||
        throw(ArgumentError("R must be unitary on the selected pair paths"))
    for (X, Y) in ((braids[1], braids[2]), (braids[2], braids[3]))
        isapprox(X * Y * X, Y * X * Y; atol=tolerance, rtol=0) ||
            throw(ArgumentError("F and R violate an adjacent braid relation in this sector"))
    end
    isapprox(braids[1] * braids[3], braids[3] * braids[1]; atol=tolerance, rtol=0) ||
        throw(ArgumentError("F and R violate distant exchange commutation in this sector"))
    return nothing
end

function four_fusion_tables(paths, charges, charge, total, multiplicity, F, R, atol)
    check_four_fusion_tables(F, R)
    entries = Iterators.flatten((block isa Number ? (block,) : block for block in values(R)))
    coefficients = Iterators.flatten((Iterators.flatten(values(F)), entries))
    T = Complex{fusion_precision(coefficients)}
    n = length(first(paths))
    tolerance = fusion_tolerance(atol, coefficients, typeof(real(zero(T))), n)
    states = map(FOUR_FUSION_TREES, paths) do tree, labels
        map(label -> four_fusion_vertices(tree, label, charge, total), labels)
    end
    cache = Dict{NTuple{4,Symbol},Any}()
    moves = map(move -> lift_fusion_move(T, move, states, F, charges, multiplicity, tolerance, cache),
                FOUR_FUSION_MOVES)
    first_move, middle_move, last_move, to_pairs, from_right = moves
    inner_right = first_move * middle_move
    right = inner_right * last_move
    isapprox(right, to_pairs * from_right; atol=tolerance, rtol=0) ||
        throw(ArgumentError("the local F blocks violate the pentagon in this sector"))
    transports = (Matrix{T}(LinearAlgebra.I, n, n), first_move, inner_right, right, to_pairs)

    # Each adjacent pair is first fused in at least one of these trees.
    exposed = ((1, 3), (2, 6), (5, 12))
    braids = map(exposed) do (tree, pair)
        local_exchange = four_fusion_exchange(T, states[tree], pair, R, charge, multiplicity)
        return tree == 1 ? local_exchange : transports[tree] * local_exchange * transports[tree]'
    end
    check_four_fusion_braids(braids, tolerance)
    actions = ntuple(length(transports)) do index
        transport = transports[index]
        return map(B -> fusion_table(index == 1 ? B : transport' * B * transport), braids)
    end
    return (; moves=map(fusion_table, moves), transports=map(fusion_table, transports), actions)
end

function four_fusion_basis(space, name, paths)
    axis(prefix...) = Tuple(unique(path[length(prefix) + 1] for path in paths
                                  if all(i -> isequal(path[i], prefix[i]), eachindex(prefix))))
    domains = (first_charge=axis(), second_charge=axis, first_vertex=axis,
               second_vertex=axis, root_vertex=axis)
    schema = ((:fusion_paths, paths), (:fusion_vertex,), (:fusion_vertex,),
              (:fusion_vertex,), (:fusion_vertex,))
    reference = BasisFamilyReference((:SymbolicQuantumTheory,), :FusionTreeSector, name, schema)
    return DeclaredBasisFamily(FusionPathCheck(paths), reference, space; index_domains=domains)
end

function build_four_fusion_sector(name, charge, total, vacuum, charges, paths, tables)
    label = Property(:fusion_sector, 4, charge, total, vacuum)
    space = HilbertSpace(name; dimension=length(first(paths)), properties=(label,))
    families = NamedTuple{FOUR_FUSION_BASES}(map((key, order) -> four_fusion_basis(space, key, order),
                                               FOUR_FUSION_BASES, values(paths)))
    generator = DeclaredOperatorFamily((:SymbolicQuantumTheory,), :FusionTreeSector, :B, (:i,), space, ();
                                       check_indices=ModeSiteCheck(3))
    operators = ntuple(generator, 3)
    rules = map(values(families), values(paths), tables.actions) do family, order, action
        forward = map((B, matrix) -> (B, fusion_basis_action(family, order, matrix), false),
                      operators, action)
        reverse = map((B, matrix) -> (B', fusion_basis_action(family, order, fusion_adjoint_table(matrix)), false),
                      operators, action)
        return basis_rules(space, family, (forward..., reverse...))
    end
    algebra = QAlgebra(space; families, operator_families=(; B=generator), actions=(Iterators.flatten(rules)...,))
    return FusionTreeSector(algebra, charge, total, vacuum, charges, paths, tables)
end

"""
    FusionTreeSector(name::Symbol, charge::Symbol, total::Symbol;
                     vacuum::Symbol, fusion, F, R, charges=nothing,
                     max_paths=256, atol=nothing)

Represent four identical external charges in a fixed total-charge sector. The
five basis properties `left`, `inner_left`, `inner_right`, `right` and `pairs`
represent (((12)3)4), ((1(23))4), (1((23)4)), (1(2(34))) and ((12)(34)).
Each entry of `sector.paths` gives the corresponding matrix order. A label
(c₁, c₂, μ₁, μ₂, μ₃) records the two nonroot internal charges followed by the
three fusion-vertex multiplicity indices, all in postorder. Supply these five
indices to the chosen basis.

Use a dictionary `fusion[(a,b,c)]` of nonnegative integer multiplicities.
An omitted entry is zero, except that the vacuum acts as a unit. The
optional `charges` lists all charge symbols in the desired order, which
defaults to sorted order. The constructor checks `max_paths` before
enumerating each multiplicity product and building any dense tables.

The matrix `F[(a,b,c,d)]` takes local right coordinates a(bc) to left
coordinates (ab)c, both at total d. The labels for each side run over
the intermediate charge in `charges` order, then the pair fusion index,
then the local root index. This order applies even when one of a, b or c
is itself an internal charge. Supply all used blocks explicitly, including
ones involving the vacuum. The value `R[x]` is either a scalar phase times the identity
or a square matrix on the multiplicity of the two external charges fusing
to x. Other vertices are spectators for that exchange.

Use `sector.B[1]`, `sector.B[2]` and `sector.B[3]` for the adjacent
exchanges and `fusion_recoupling(sector, target, source)` to move between
basis coordinates. The supplied data are checked numerically for local
unitarity, the selected pentagon and the braid relations in this sector.
Call the sector with a fresh name to reuse its data on an independent space.
"""
function FusionTreeSector(name::Symbol, charge::Symbol, total::Symbol; vacuum::Symbol,
                          fusion::AbstractDict, F::AbstractDict, R::AbstractDict,
                          charges=nothing, max_paths=256, atol=nothing)
    check_fusion_data(fusion, vacuum)
    max_paths isa Integer && !(max_paths isa Bool) && 0 < max_paths <= typemax(Int) ||
        throw(ArgumentError("max_paths must be a positive machine-sized integer"))
    charges = fusion_tree_charges(fusion, vacuum, (charge,), total, charges)
    multiplicity(a, b, c) = fusion_multiplicity(fusion, vacuum, a, b, c)
    paths = map(tree -> four_fusion_paths(tree, charges, charge, total, multiplicity, max_paths),
                FOUR_FUSION_TREES)
    n = length(first(paths))
    n > 0 && all(order -> length(order) == n, paths) ||
        throw(DimensionMismatch("the five tree bases must have the same positive dimension"))
    tables = four_fusion_tables(paths, charges, charge, total, multiplicity, F, R, atol)
    return build_four_fusion_sector(name, charge, total, vacuum, charges,
                                   NamedTuple{FOUR_FUSION_BASES}(paths), tables)
end

function (sector::FusionTreeSector)(name::Symbol)
    return build_four_fusion_sector(name, sector.charge, sector.total, sector.vacuum,
                                    sector.charges, sector.paths, getfield(sector, :_tables))
end

fusion_table_matrix(table) = [table[i][j] for i in eachindex(table), j in eachindex(table)]

"""
    fusion_recoupling(sector::FusionTreeSector, target::Symbol, source::Symbol)

Return the numerical matrix taking source coordinates to target coordinates.
For trees separated by one elementary move this returns the lifted local
matrix or its adjoint. Other changes use the pentagon-verified transports
through the left tree.
"""
function fusion_recoupling(sector::FusionTreeSector, target::Symbol, source::Symbol)
    i, j = map(key -> findfirst(isequal(key), FOUR_FUSION_BASES), (target, source))
    (i === nothing || j === nothing) && throw(ArgumentError("unknown fusion tree"))
    tables = getfield(sector, :_tables)
    i == j && return fusion_table_matrix(tables.transports[1])
    for (index, (left, right, _...)) in pairs(FOUR_FUSION_MOVES)
        i == left && j == right && return fusion_table_matrix(tables.moves[index])
        i == right && j == left && return fusion_table_matrix(tables.moves[index])'
    end
    return fusion_table_matrix(tables.transports[i])' * fusion_table_matrix(tables.transports[j])
end
