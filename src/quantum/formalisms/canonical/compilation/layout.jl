import LinearAlgebra

function compilation_is_identity(expr::CanonicalExpr)::Bool
    atom = quantum_leaf(expr)
    return atom !== nothing && canonical_role(atom) isa OperatorRole &&
           !has_restricted_domain(atom) && is_identity_chain(atom)
end

function compilation_word_kind(expr::CanonicalExpr)
    if expr.method === identity
        atom = quantum_leaf(expr)
        atom !== nothing && canonical_role(atom) isa OperatorRole &&
            !has_restricted_domain(atom) || return nothing
        is_identity_chain(atom) && return :identity
        return atom.method === zero ? :zero : :operator
    elseif expr.method === adjoint
        return compilation_word_kind(only(expr.arguments))
    elseif expr.method === (*)
        kind = :identity
        for factor in expr.arguments
            factor_kind = compilation_word_kind(factor)
            factor_kind === nothing && return nothing
            if kind !== :zero && factor_kind !== :identity
                kind = factor_kind
            end
        end
        return kind
    end
    return nothing
end

function compilation_space(value, relations)
    space = value isa QAlgebra ? value.space : value
    space isa AbstractSpace || throw(ArgumentError("compile requires Hilbert spaces or their algebra instances"))
    any(pairing_choices(space)) do pairing
        isequal(pairing.field, ComplexField()) && satisfies(space, Hilbert(pairing), relations)
    end || throw(ArgumentError("compile requires complex Hilbert spaces"))
    return space
end

function validate_compilation_endpoints(expr, positions)
    endpoints = quantum_endpoint_data(expr)
    !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs) ||
        throw(DimensionMismatch("compile requires an endomorphism on the selected systems"))
    full_quantum_operator_domain(expr) ||
        throw(ArgumentError("compile requires a full-domain operator"))
    all(system -> haskey(positions, system), canonical_expression_systems(expr)) ||
        throw(DimensionMismatch("the expression uses a system missing from the compilation layout"))
    return endpoints.inputs
end

function compilation_binding(key, matrix, positions)
    message = "operator bindings require single-space operator atoms, adjoints or scalar-free products"
    key isa CanonicalExpr || throw(ArgumentError(message))
    kind = compilation_word_kind(key)
    kind === nothing && throw(ArgumentError(message))
    inputs, outputs = quantum_endpoint_data(key)
    length(inputs) == length(outputs) == 1 && isequal(only(inputs), only(outputs)) ||
        throw(ArgumentError(message))
    boundary = only(inputs)
    slot = get(positions, boundary.space, 0)
    slot > 0 || throw(DimensionMismatch("an operator binding uses a system missing from the compilation layout"))
    matrix isa AbstractMatrix || throw(ArgumentError("each operator binding requires a numeric matrix"))
    size(matrix, 1) == size(matrix, 2) ||
        throw(DimensionMismatch("operator binding matrices must be square"))
    return (; slot, boundary, kind)
end

function bind_compilation_dimension!(dimensions, slot, count)
    dimension = dimensions[slot]
    if dimension !== nothing && dimension != count
        throw(DimensionMismatch("operator matrix sizes disagree with the dimension of their system"))
    end
    dimensions[slot] = count
    return nothing
end

function bind_compilation_boundary!(boundaries, slot, boundary)
    current = boundaries[slot]
    current === nothing || isequal(current, boundary) ||
        throw(DimensionMismatch("operator bindings on a system must use the same Hilbert pairing"))
    boundaries[slot] = boundary
    return nothing
end

function snapshot_compilation_matrix(matrix, kind)
    type = eltype(matrix)
    infer_type = !(isconcretetype(type) && type <: Number)
    snapshot = Matrix{infer_type ? Number : type}(undef, size(matrix))
    infer_type && (type = Union{})
    for (column, col) in enumerate(axes(matrix, 2)), (row, idx) in enumerate(axes(matrix, 1))
        entry = matrix[idx, col]
        entry isa Number && is_concrete_scalar(entry) && isfinite(entry) ||
            throw(ArgumentError("operator matrices must contain finite concrete numbers"))
        if kind === :identity
            (row == column ? isone(entry) : iszero(entry)) ||
                throw(ArgumentError("an identity binding requires the identity matrix"))
        elseif kind === :zero
            iszero(entry) || throw(ArgumentError("a zero operator binding requires the zero matrix"))
        end
        snapshot[row, column] = isbits(entry) ? entry : deepcopy(entry)
        infer_type && (type = promote_type(type, typeof(entry)))
    end
    if infer_type && isconcretetype(type) && type <: Number
        promoted = Matrix{type}(snapshot)
        all(isfinite, promoted) && return promoted
    end
    return snapshot
end

function embed_compilation_matrix(matrix, slot, dimensions, total)
    total == 0 && return Matrix{eltype(matrix)}(undef, 0, 0)
    left = prod(dimensions[1:slot-1])
    right = prod(dimensions[slot+1:end])
    left == right == 1 && return matrix

    # Fill the blocks of kron(I_left, matrix, I_right) directly.
    dimension = dimensions[slot]
    result = zeros(eltype(matrix), total, total)
    for j in axes(matrix, 2), i in axes(matrix, 1)
        entry = matrix[i, j]
        for outer in 0:left-1
            row = (outer * dimension + i - 1) * right
            column = (outer * dimension + j - 1) * right
            for inner in 1:right
                result[row + inner, column + inner] = entry
            end
        end
    end
    return result
end

function compilation_layout(expr::CanonicalExpr, spaces, operators::AbstractDict)
    relations = Relations()
    ordered = spaces isa Union{Tuple,AbstractVector} ? Tuple(spaces) : (spaces,)
    systems = map(value -> compilation_space(value, relations), ordered)
    isempty(systems) && throw(ArgumentError("compile requires at least one Hilbert space"))
    allunique(systems) || throw(ArgumentError("the compilation layout cannot repeat a Hilbert space"))
    positions = Dict(space => index for (index, space) in pairs(systems))
    inputs = validate_compilation_endpoints(expr, positions)
    dimensions = Union{Int,Nothing}[]
    boundaries = Union{CanonicalBoundary,Nothing}[nothing for _ in systems]
    for space in systems
        dimension = tensor_factor_dimension(space, ComplexField(), relations)
        dimension === nothing || 0 <= dimension <= typemax(Int) ||
            throw(ArgumentError("a Hilbert-space dimension in the compilation layout is too large"))
        push!(dimensions, dimension === nothing ? nothing : Int(dimension))
    end
    for boundary in inputs
        bind_compilation_boundary!(boundaries, positions[boundary.space], boundary)
    end

    bindings = Tuple{CanonicalExpr,AbstractMatrix,Int,Symbol}[]
    for (key, matrix) in operators
        (; slot, boundary, kind) = compilation_binding(key, matrix, positions)
        bind_compilation_boundary!(boundaries, slot, boundary)
        bind_compilation_dimension!(dimensions, slot, size(matrix, 1))
        push!(bindings, (key, matrix, slot, kind))
    end
    any(isnothing, dimensions) &&
        throw(ArgumentError("each compilation system needs a declared dimension or an operator matrix"))
    shape = Tuple(Int(dimension) for dimension in dimensions)
    total = prod(big, shape)
    total <= isqrt(div(typemax(Int), sizeof(Int))) ||
        throw(ArgumentError("the compilation layout is too large for a dense matrix"))
    joint_dimension = Int(total)

    snapshots = [snapshot_compilation_matrix(matrix, kind) for (_, matrix, _, kind) in bindings]
    embedded = Dict{CanonicalExpr,Matrix}()
    for ((key, _, slot, _), snapshot) in zip(bindings, snapshots)
        embedded[key] = embed_compilation_matrix(snapshot, slot, shape, joint_dimension)
    end
    unit = Matrix{Int}(LinearAlgebra.I, joint_dimension, joint_dimension)
    return (; spaces=systems, dimensions=shape, operators=embedded, unit)
end
