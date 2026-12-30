numeric_ket_binding_data(vector::AbstractVector) = (vector, nothing)
numeric_ket_binding_data(value) = throw(ArgumentError("ket bindings require a numeric vector or native ket"))
numeric_ket_subspaces(space) = (space,)
numeric_ket_space_dimension(space) = throw(ArgumentError("unsupported native ket dimensions"))
numeric_ket_wrap(::Nothing, vector, dimensions) = vector

function resolve_numeric_ket_indices(expr, values)
    isempty(values) && return expr
    indices = free_indices(expr)
    replacements = Dict(index => values[index] for index in indices if haskey(values, index))
    return isempty(replacements) ? expr : substitute(expr, replacements)
end

function numeric_ket_weight(coefficient, values, precision)
    value = typed_compilation_coefficient(coefficient, values, precision)
    value isa Number && numerically_closed(value) ||
        throw(ArgumentError("supply numeric values for all scalar parameters of a ket"))
    return checked_compilation_scalar(fold_numerical_scalar(value))
end

function numeric_ket_boundaries(expr)
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && !isempty(endpoints.outputs) ||
        throw(ArgumentError("expected a ket expression"))
    # Endpoint traversal follows composition. Tensor coordinates use written order.
    return map(canonical_expression_systems(expr)) do system
        match = findfirst(boundary -> isequal(boundary.space, system), endpoints.outputs)
        match === nothing && throw(ArgumentError("a numeric ket cannot contain a closed subsystem"))
        return endpoints.outputs[match]
    end
end

function bind_numeric_ket_space!(native_spaces, slot, space)
    space === nothing && return
    current = native_spaces[slot]
    current === nothing || current == space ||
        throw(DimensionMismatch("native bindings on a ket subsystem have different tensor dimensions"))
    native_spaces[slot] = space
end

function numeric_ket_coordinates(vector, slots, layout, dimensions)
    slots == layout && return vector
    # Julia's first array index changes fastest, opposite to the Kronecker order.
    shape = Tuple(dimensions[index] for index in reverse(slots))
    permutation = Tuple(findfirst(isequal(index), reverse(slots)) for index in reverse(layout))
    return vec(permutedims(reshape(Vector(vector), shape), permutation))
end

function numeric_ket_component(term, bindings, layout, dimensions)
    direct = get(bindings, term, nothing)
    if direct !== nothing
        return numeric_ket_coordinates(direct.vector, direct.slots, layout, dimensions)
    end

    if term.method === (*)
        factors = [get(bindings, factor, nothing) for factor in term.arguments]
        if all(factor -> factor !== nothing && length(factor.slots) == 1, factors)
            slots = Tuple(only(factor.slots) for factor in factors)
            if length(slots) == length(layout) && allunique(slots)
                vectors = map(layout) do slot
                    return factors[findfirst(isequal(slot), slots)].vector
                end
                return foldl(kron, vectors)
            end
        end
    end
    throw(ArgumentError("missing numeric ket binding for $(repr(term))"))
end

function bind_numeric_ket!(bindings, term, value, positions, boundaries, dimensions, native_spaces;
                           snapshot=false)
    local_boundaries = numeric_ket_boundaries(term)
    slots = Tuple(get(positions, boundary.space, 0) for boundary in local_boundaries)
    all(!iszero, slots) || throw(DimensionMismatch("a ket binding uses an unselected Hilbert space"))
    for (boundary, slot) in zip(local_boundaries, slots)
        bind_compilation_boundary!(boundaries, slot, boundary)
    end
    vector, native = numeric_ket_binding_data(value)
    all(x -> x isa Number && is_concrete_scalar(x) && isfinite(x), vector) ||
        throw(ArgumentError("ket bindings must contain finite concrete numbers"))
    if length(slots) == 1
        slot = only(slots)
        bind_compilation_dimension!(dimensions, slot, length(vector))
        bind_numeric_ket_space!(native_spaces, slot, native)
    elseif native !== nothing
        subspaces = numeric_ket_subspaces(native)
        length(slots) == length(subspaces) ||
            throw(DimensionMismatch("native ket dimensions must match the written systems of its binding"))
        for (slot, space) in zip(slots, subspaces)
            bind_compilation_dimension!(dimensions, slot, numeric_ket_space_dimension(space))
            bind_numeric_ket_space!(native_spaces, slot, space)
        end
    end
    haskey(bindings, term) && throw(ArgumentError("duplicate ket bindings after scalar substitution"))
    bindings[term] = (; vector=snapshot ? copy(vector) : vector, slots)
end

function numeric_state_generators(states::AbstractDict)
    generators = Dict{Tuple{BasisFamilyReference,AbstractSpace},Any}()
    for (member, generator) in states
        family = member isa BoundQuantumFamily ? member.family : member
        family isa DeclaredBasisFamily ||
            throw(ArgumentError("states keys must be declared state families such as q.number"))
        key = (family.reference, family.space)
        haskey(generators, key) && throw(ArgumentError("duplicate numerical generator for a state family"))
        generators[key] = generator
    end
    return generators
end

numeric_state_generators(generator) = generator

function numeric_generated_ket(generator, term)
    generator === nothing && return nothing
    atom = quantum_leaf(term)
    atom === nothing && return nothing
    role = canonical_role(atom)
    role isa KetRole || return nothing
    label = canonical_label(atom)
    label isa BasisKetLabel || return nothing
    if generator isa AbstractDict
        generator = get(generator, (basis_reference(label), role.system), nothing)
        generator === nothing && return nothing
    end
    labels = map(scalar_raw, basis_indices(label))
    all(value -> value isa Symbol || (value isa Number && is_concrete_scalar(value) && isfinite(value)), labels) ||
        throw(ArgumentError("supply concrete values for all labels of $(repr(term))"))
    applicable(generator, labels...) ||
        throw(ArgumentError("the states generator must accept the labels of $(repr(term))"))
    return Some(generator(labels...))
end

function generate_numeric_ket_bindings!(bindings, term, generators, positions, boundaries, dimensions, native_spaces)
    haskey(bindings, term) && return
    factors = term.method === (*) ? term.arguments : (term,)
    for factor in factors
        haskey(bindings, factor) && continue
        value = numeric_generated_ket(generators, factor)
        value === nothing &&
            throw(ArgumentError("missing numeric ket binding for $(repr(factor))"))
        bind_numeric_ket!(bindings, factor, something(value), positions, boundaries, dimensions, native_spaces;
                          snapshot=true)
    end
end

function check_numeric_ket_dimension(dimensions, max_dims)
    total = prod(dimension -> big(something(dimension, 1)), dimensions)
    total <= min(max_dims, typemax(Int)) ||
        throw(ArgumentError("the ket dimension $total exceeds the allowed max_dims=$max_dims"))
    return Int(total)
end

function numeric_ket(expr, spaces::Tuple, kets, operators, values;
                     max_terms, max_dims, storage, states=nothing, scalar=1)
    precision = mapreduce(coefficient_float_type, promote_type, Base.values(values);
                          init=coefficient_float_type(scalar))
    storage in (:auto, :dense, :sparse) ||
        throw(ArgumentError("storage must be :auto, :dense or :sparse"))
    max_dims isa Integer && !(max_dims isa Bool) && max_dims > 0 ||
        throw(ArgumentError("max_dims must be a positive integer"))
    max_terms isa Integer && !(max_terms isa Bool) && max_terms > 0 ||
        throw(ArgumentError("max_terms must be a positive integer"))
    relations = Relations()
    requested = numeric_ket_boundaries(expr)
    positions = Dict(space => index for (index, space) in pairs(spaces))
    layout = Tuple(eachindex(spaces))
    state_slots = Tuple(get(positions, boundary.space, 0) for boundary in requested)
    length(state_slots) == length(layout) && all(!iszero, state_slots) ||
        throw(DimensionMismatch("a ket must cover exactly the selected Hilbert spaces"))
    boundaries = Union{Nothing,CanonicalBoundary}[nothing for _ in spaces]
    dimensions = Union{Nothing,Int}[nothing for _ in spaces]
    native_spaces = Any[nothing for _ in spaces]
    for (boundary, slot) in zip(requested, state_slots)
        bind_compilation_boundary!(boundaries, slot, boundary)
        dimension = tensor_factor_dimension(boundary.space, ComplexField(), relations)
        if dimension !== nothing
            0 <= dimension <= typemax(Int) || throw(ArgumentError("ket subsystem dimension is too large"))
            dimensions[slot] = Int(dimension)
        end
    end
    for (key, value) in operators
        (; slot, boundary, matrix, native_space) = compilation_binding(key, value, positions)
        bind_compilation_boundary!(boundaries, slot, boundary)
        bind_compilation_dimension!(dimensions, slot, size(matrix, 1))
        bind_numeric_ket_space!(native_spaces, slot, native_space)
    end
    bindings = Dict{CanonicalExpr,NamedTuple}()
    generators = numeric_state_generators(states)
    for (key, value) in kets
        term = resolve_numeric_ket_indices(key, values)
        bind_numeric_ket!(bindings, term, value, positions, boundaries, dimensions, native_spaces)
    end
    for (; vector) in Base.values(bindings)
        precision = promote_type(precision, coefficient_float_type(eltype(vector)))
    end
    check_numeric_ket_dimension(dimensions, max_dims)

    direct = haskey(bindings, expr)
    weighted = Tuple{CanonicalExpr,Number,Number}[]
    if !direct
        components = OrderedDict{CanonicalExpr,Number}()
        for (term, coefficient) in coefficients(expr, relations; max_terms)
            bound = resolve_numeric_ket_indices(term, values)
            components[bound] = get(components, bound, 0) + coefficient
        end
        for (bound, coefficient) in components
            weight = numeric_ket_weight(coefficient, values, precision)
            iszero(weight) || push!(weighted, (bound, coefficient, weight))
        end
        if generators !== nothing
            for (bound, _, _) in weighted
                generate_numeric_ket_bindings!(bindings, bound, generators, positions,
                                               boundaries, dimensions, native_spaces)
            end
        end
    end
    for (; vector, slots) in Base.values(bindings)
        missing = filter(slot -> dimensions[slot] === nothing, slots)
        known = prod(slot -> big(something(dimensions[slot], 1)), slots)
        if length(missing) == 1 && known > 0 && rem(length(vector), known) == 0
            dimensions[only(missing)] = Int(div(length(vector), known))
        elseif isempty(missing) && known != length(vector)
            throw(DimensionMismatch("ket binding length does not match its subsystems"))
        end
    end
    any(isnothing, dimensions) &&
        throw(ArgumentError("each ket subsystem needs a declared or bound dimension"))
    shape = Tuple(Int(dimension) for dimension in dimensions)
    total = check_numeric_ket_dimension(shape, max_dims)
    for (; vector, slots) in Base.values(bindings)
        prod(slot -> big(shape[slot]), slots) == length(vector) ||
            throw(DimensionMismatch("ket binding length does not match its subsystems"))
    end
    # Try the whole ket first, then resolve only the nonzero expanded components.
    if direct
        result = copy(numeric_ket_component(expr, bindings, layout, shape))
    else
        result = nothing
        for (bound, coefficient, weight) in weighted
            vector = numeric_ket_component(bound, bindings, layout, shape)
            component_precision = promote_type(precision, coefficient_float_type(eltype(vector)))
            if component_precision !== precision
                weight = numeric_ket_weight(coefficient, values, component_precision)
            end
            contribution = weight * vector
            result = result === nothing ? contribution : result + contribution
        end
        if result === nothing
            T = precision
            complex_data = isempty(bindings)
            for (; vector) in Base.values(bindings)
                T = promote_type(T, coefficient_float_type(eltype(vector)))
                complex_data |= eltype(vector) <: Complex
            end
            storage_type = T === Union{} ? ComplexF64 : complex_data ? Complex{T} : T
            result = zeros(storage_type, Int(total))
        end
    end
    if scalar !== 1
        result_precision = promote_type(precision, coefficient_float_type(eltype(result)))
        scale = typed_compilation_coefficient(scalar, values, result_precision)
        result = scale * result
    end
    storage === :dense && (result = Vector(result))
    storage === :sparse && (result = SparseArrays.sparse(result))
    first_native = findfirst(!isnothing, native_spaces)
    backend = compilation_backend(first_native === nothing ? nothing : native_spaces[first_native],
                                  Tuple(native_spaces), shape)
    return numeric_ket_wrap(backend, result, shape)
end
