numeric_ket_binding_data(vector::AbstractVector) = (vector, nothing)
numeric_ket_binding_data(value) = throw(ArgumentError("ket bindings require a numeric vector or native ket"))
numeric_ket_subspaces(space) = (space,)
numeric_ket_space_dimension(space) = throw(ArgumentError("unsupported native ket dimensions"))
numeric_ket_wrap(::Nothing, vector, dimensions) = vector

# An implicit basis assignment carries only the selected coordinate and size.
struct KetAxisCoordinate <: AbstractVector{Int}
    index::Int
    dimension::Int
end

Base.IndexStyle(::Type{KetAxisCoordinate}) = IndexLinear()
Base.size(coordinate::KetAxisCoordinate) = (coordinate.dimension,)
Base.iszero(coordinate::KetAxisCoordinate) = coordinate.index == 0
Base.copy(coordinate::KetAxisCoordinate) = coordinate
function Base.getindex(coordinate::KetAxisCoordinate, index::Int)
    @boundscheck checkbounds(coordinate, index)
    return Int(coordinate.index == index)
end

function materialize_ket_vector(coordinate::KetAxisCoordinate)
    iszero(coordinate) && return SparseArrays.spzeros(Int, coordinate.dimension)
    return SparseArrays.sparsevec([coordinate.index], [1], coordinate.dimension)
end

function Base.:*(weight::Number, coordinate::KetAxisCoordinate)
    scaled = weight * 1
    iszero(coordinate) && return SparseArrays.spzeros(typeof(scaled), coordinate.dimension)
    return SparseArrays.sparsevec([coordinate.index], [scaled], coordinate.dimension)
end

materialize_ket_vector(vector::AbstractVector) = vector

struct PreparedTensorKet{V<:Tuple}
    factors::V
end

materialize_ket_vector(tensor::PreparedTensorKet) =
    foldl(kron, map(materialize_ket_vector, tensor.factors))

ket_payload_precision(vector::AbstractVector) = coefficient_float_type(eltype(vector))
ket_payload_precision(tensor::PreparedTensorKet) =
    mapreduce(ket_payload_precision, promote_type, tensor.factors)

function resolve_numeric_ket_indices(expr, values)
    isempty(values) && return expr
    indices = free_indices(expr)
    replacements = Dict(index => values[index] for index in indices if haskey(values, index))
    return isempty(replacements) ? expr : substitute(expr, replacements)
end

function numeric_ket_weight(coefficient, values, precision, memo=nothing)
    value = memo === nothing ? typed_compilation_coefficient(coefficient, values, precision) :
            typed_compilation_coefficient(coefficient, memo)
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

function numeric_ket_payload(term, bindings, layout, dimensions; missing_ok=false)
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
                if all(vector -> vector isa KetAxisCoordinate, vectors)
                    any(iszero, vectors) &&
                        return KetAxisCoordinate(0, prod(length, vectors))
                    coordinate, dimension = 0, 1
                    for vector in vectors
                        coordinate = coordinate * vector.dimension + vector.index - 1
                        dimension *= vector.dimension
                    end
                    return KetAxisCoordinate(coordinate + 1, dimension)
                end
                return PreparedTensorKet(vectors)
            end
        end
    end
    missing_ok && return nothing
    throw(ArgumentError("missing numeric ket binding for $(repr(term))"))
end

numeric_ket_component(term, bindings, layout, dimensions) =
    materialize_ket_vector(numeric_ket_payload(term, bindings, layout, dimensions))

valid_numeric_ket_storage(vector) =
    all(x -> x isa Number && is_concrete_scalar(x) && isfinite(x), vector)
valid_numeric_ket_storage(::KetAxisCoordinate) = true

function bind_numeric_ket!(bindings, term, value, positions, boundaries, dimensions, native_spaces;
                           snapshot=false)
    local_boundaries = numeric_ket_boundaries(term)
    slots = Tuple(get(positions, boundary.space, 0) for boundary in local_boundaries)
    all(!iszero, slots) || throw(DimensionMismatch("a ket binding uses an unselected Hilbert space"))
    for (boundary, slot) in zip(local_boundaries, slots)
        bind_compilation_boundary!(boundaries, slot, boundary)
    end
    vector, native = numeric_ket_binding_data(value)
    valid_numeric_ket_storage(vector) ||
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
    haskey(bindings, term) && return true
    complete = true
    factors = term.method === (*) ? term.arguments : (term,)
    for factor in factors
        haskey(bindings, factor) && continue
        value = numeric_generated_ket(generators, factor)
        if value === nothing
            complete = false
            continue
        end
        bind_numeric_ket!(bindings, factor, something(value), positions, boundaries, dimensions, native_spaces;
                          snapshot=true)
    end
    return complete
end

function numeric_ket_projection_zero(term, bindings)
    direct = get(bindings, term, nothing)
    direct === nothing || return iszero(direct.vector)
    term.method === (*) || return false
    return any(term.arguments) do factor
        binding = get(bindings, factor, nothing)
        binding !== nothing && iszero(binding.vector)
    end
end

function known_numeric_ket_zero(coefficient, values)
    raw = scalar_raw(coefficient)
    raw isa Number && is_concrete_scalar(raw) && return iszero(raw)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(raw) || return false
    return iszero(get(values, coefficient, 1))
end

function check_numeric_ket_dimension(dimensions, max_dims)
    total = prod(dimension -> big(something(dimension, 1)), dimensions)
    total <= min(max_dims, typemax(Int)) ||
        throw(ArgumentError("the ket dimension $total exceeds the allowed max_dims=$max_dims"))
    return Int(total)
end

function check_numeric_ket_options(storage, max_dims, max_terms)
    storage in (:auto, :dense, :sparse) ||
        throw(ArgumentError("storage must be :auto, :dense or :sparse"))
    max_dims isa Integer && !(max_dims isa Bool) && max_dims > 0 ||
        throw(ArgumentError("max_dims must be a positive integer"))
    max_terms isa Integer && !(max_terms isa Bool) && max_terms > 0 ||
        throw(ArgumentError("max_terms must be a positive integer"))
end

numeric_local_label_count(labels) = cartesian_label_axes(labels) ?
    prod(big ∘ explicit_basis_order_size, labels) : explicit_basis_order_size(labels)

function numeric_ket_axes(families, labels, max_dims)
    if length(families) == 1
        check_numeric_ket_dimension((numeric_local_label_count(labels),), max_dims)
        return (matrix_family_labels(only(families), labels),)
    end
    length(labels) == length(families) ||
        throw(ArgumentError("a Cartesian selection needs one label selection per family"))
    sizes = map(numeric_local_label_count, labels)
    foreach(size -> check_numeric_ket_dimension((size,), max_dims), sizes)
    check_numeric_ket_dimension(sizes, max_dims)
    return map(matrix_family_labels, families, labels)
end

function cartesian_ket_coordinates(axes)
    dimensions = map(length, axes)
    maps = map(axis -> Dict(label => index for (index, label) in pairs(axis)), axes)
    locate = function (label)
        position = 0
        for (axis, dimension, local_label) in zip(maps, dimensions, label)
            coordinate = get(axis, local_label, 0)
            coordinate == 0 && return 0
            position = position * dimension + coordinate - 1
        end
        return position + 1
    end
    return (; dimension=prod(dimensions), locate)
end

function selected_joint_ket_coordinates(families, labels, max_dims)
    check_numeric_ket_dimension((explicit_basis_order_size(labels),), max_dims)
    order = joint_matrix_labels(families, labels)
    positions = Dict(label => index for (index, label) in pairs(order))
    return (; dimension=length(order), locate=label -> get(positions, label, 0))
end

function numeric_coordinate_label(term, slots, families)
    factors = term.method === (*) ? term.arguments : (term,)
    length(factors) == length(families) ||
        throw(ArgumentError("the ket must contain one basis state per selected family"))
    indices = Vector{Tuple}(undef, length(families))
    for factor in factors
        atom = quantum_leaf(factor)
        label = atom === nothing ? nothing : canonical_label(atom)
        label isa BasisKetLabel ||
            throw(ArgumentError("direct ket coordinates require kets from the selected basis families"))
        slot = get(slots, canonical_role(atom).system, 0)
        slot != 0 && !isassigned(indices, slot) && basis_reference(label) == families[slot].reference ||
            throw(ArgumentError("the ket contains a basis family outside the selected layout"))
        indices[slot] = basis_index_tuple(basis_indices(label))
    end
    return Tuple(indices)
end

function enumerated_numeric_ket(expr, states, labels, spaces, kets, operators, values;
                                max_terms, max_dims, storage, scalar, prepare_parameters=nothing)
    check_numeric_ket_options(storage, max_dims, max_terms)
    bases = states isa BoundQuantumFamily ? (states,) : states
    bases isa Tuple{Vararg{BoundQuantumFamily}} && !isempty(bases) ||
        throw(ArgumentError("explicit ket labels require an ordered selection of orthonormal basis families"))
    families = map(matrix_family, bases)
    systems = map(family -> family.space, families)
    allunique(systems) || throw(ArgumentError("ket basis families must act on distinct Hilbert spaces"))
    spaces === nothing || isequal(spaces, systems) ||
        throw(ArgumentError("spaces must follow the same order as states and labels"))
    filter!(pair -> all(system -> system in systems, canonical_expression_systems(first(pair))), kets)
    any(key -> only(canonical_expression_systems(key)) in systems, keys(operators)) &&
        throw(ArgumentError("explicit ket labels cannot be combined with operator assignments on the selected systems"))
    boundaries = map(family_boundary, families)
    same_joint_boundaries(numeric_ket_boundaries(expr), boundaries) ||
        throw(DimensionMismatch("the ket endpoints must match the selected basis families"))
    cartesian = length(families) == 1 ||
                labels isa Tuple && !isempty(labels) && all(local_label_selection, labels)
    axes = cartesian ? numeric_ket_axes(families, labels, max_dims) : nothing
    if !isempty(kets) && cartesian
        generators = Dict(map(bases, axes) do basis, axis
            positions = Dict(label => index for (index, label) in pairs(axis))
            generator = function (indices...)
                index = get(positions, basis_index_tuple(indices), 0)
                return KetAxisCoordinate(index, length(axis))
            end
            return basis => generator
        end)
        return numeric_ket(expr, systems, kets, Dict(), values;
                           max_terms, max_dims, storage, states=generators, scalar,
                           projected_shape=length.(axes), prepare_parameters)
    end
    coordinates = cartesian ? cartesian_ket_coordinates(axes) :
                  selected_joint_ket_coordinates(families, labels, max_dims)
    return enumerated_ket_vector(expr, families, systems, boundaries, coordinates, kets, values;
                                 max_terms, storage, scalar, prepare_parameters)
end

struct UnresolvedNumericalKetLabel <: Exception
    message::String
end

Base.showerror(io::IO, error::UnresolvedNumericalKetLabel) = print(io, error.message)

function prepared_numeric_ket_term(term)
    isempty(free_indices(term)) ||
        throw(UnresolvedNumericalKetLabel("a reusable ket evaluator requires fixed basis labels"))
    return term
end

function enumerated_ket_vector(expr, families, systems, boundaries, coordinates, kets, values;
                               max_terms, storage, scalar, prepare_parameters=nothing)
    (; dimension, locate) = coordinates
    bindings = Dict{CanonicalExpr,AbstractVector}()
    for (term, vector) in kets
        same_joint_boundaries(numeric_ket_boundaries(term), boundaries) ||
            throw(ArgumentError("non-Cartesian ket selections require whole joint ket assignments"))
        vector isa AbstractVector ||
            throw(ArgumentError("non-Cartesian ket selections require raw vectors"))
        length(vector) == dimension ||
            throw(DimensionMismatch("ket binding length must match the joint label selection"))
        all(x -> x isa Number && is_concrete_scalar(x) && isfinite(x), vector) ||
            throw(ArgumentError("ket bindings must contain finite concrete numbers"))
        bound = prepare_parameters === nothing ? resolve_numeric_ket_indices(term, values) :
                prepared_numeric_ket_term(term)
        haskey(bindings, bound) && throw(ArgumentError("duplicate ket bindings after scalar substitution"))
        bindings[bound] = prepare_parameters === nothing ? vector : copy(vector)
    end
    precision = mapreduce(coefficient_float_type, promote_type, Base.values(values);
                          init=coefficient_float_type(scalar))
    for vector in Base.values(bindings)
        precision = promote_type(precision, coefficient_float_type(eltype(vector)))
    end
    direct_key = isempty(bindings) || prepare_parameters !== nothing ? expr : resolve_numeric_ket_indices(expr, values)
    direct = get(bindings, direct_key, nothing)
    if direct !== nothing
        if prepare_parameters !== nothing
            prepared_numeric_ket_term(direct_key)
            return prepare_ket_constant(direct, prepare_parameters, scalar, storage, nothing, (dimension,);
                                        base_precision=ket_binding_precision(bindings, scalar))
        end
        return finish_enumerated_ket(copy(direct), values, precision, storage, scalar)
    end
    slots = Dict(system => index for (index, system) in pairs(systems))
    components = OrderedDict{Int,Number}()
    mapped = OrderedDict{CanonicalExpr,Number}()
    for (term, coefficient) in coefficients(expr; max_terms)
        bound = prepare_parameters === nothing ? resolve_numeric_ket_indices(term, values) :
                prepared_numeric_ket_term(term)
        if haskey(bindings, bound)
            iszero(bindings[bound]) || (mapped[bound] = get(mapped, bound, 0) + coefficient)
            continue
        end
        label = numeric_coordinate_label(bound, slots, families)
        index = locate(label)
        index == 0 && continue
        components[index] = get(components, index, 0) + coefficient
    end
    if prepare_parameters !== nothing
        return prepare_enumerated_ket(components, mapped, bindings, dimension, prepare_parameters,
                                      scalar, storage)
    end
    memo = precision === Union{} ? nothing : CompilationScalarMemo(values, precision)
    weights = map(coefficient -> numeric_ket_weight(coefficient, values, precision, memo),
                  collect(Base.values(components)))
    indices = collect(keys(components))
    result = assemble_ket_coordinates(indices, weights, dimension, precision, storage)
    for (term, coefficient) in mapped
        result += numeric_ket_weight(coefficient, values, precision, memo) * bindings[term]
    end
    return finish_enumerated_ket(result, values, precision, storage, scalar)
end

function assemble_ket_coordinates(indices, weights, dimension, precision, storage)
    T = isempty(weights) ? (precision === Union{} ? ComplexF64 : precision) :
        mapreduce(typeof, promote_type, weights)
    if storage === :sparse
        return SparseArrays.sparsevec(indices, T.(weights), dimension)
    else
        dense = zeros(T, dimension)
        dense[indices] = weights
        return dense
    end
end

function finish_enumerated_ket(result, values, precision, storage, scalar)
    if scalar !== 1
        result_precision = promote_type(precision, coefficient_float_type(eltype(result)))
        result = typed_compilation_coefficient(scalar, values, result_precision) * result
    end
    storage === :dense && return Vector(result)
    storage === :sparse && return SparseArrays.dropzeros!(SparseArrays.sparse(result))
    return result
end

function numeric_ket(expr, spaces::Tuple, kets, operators, values;
                     max_terms, max_dims, storage, states=nothing, scalar=1, projected_shape=nothing,
                     prepare_parameters=nothing)
    precision = mapreduce(coefficient_float_type, promote_type, Base.values(values);
                          init=coefficient_float_type(scalar))
    check_numeric_ket_options(storage, max_dims, max_terms)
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
        dimension = projected_shape === nothing ?
                    tensor_factor_dimension(boundary.space, ComplexField(), relations) : projected_shape[slot]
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
        term = prepare_parameters === nothing ? resolve_numeric_ket_indices(key, values) :
               prepared_numeric_ket_term(key)
        bind_numeric_ket!(bindings, term, value, positions, boundaries, dimensions, native_spaces;
                          snapshot=prepare_parameters !== nothing)
    end
    for (; vector) in Base.values(bindings)
        precision = promote_type(precision, coefficient_float_type(eltype(vector)))
    end
    check_numeric_ket_dimension(dimensions, max_dims)

    direct_term = prepare_parameters !== nothing || projected_shape === nothing || isempty(kets) ?
                  expr : resolve_numeric_ket_indices(expr, values)
    direct = haskey(bindings, direct_term)
    weighted = Tuple{CanonicalExpr,Number,Number}[]
    if !direct
        components = OrderedDict{CanonicalExpr,Number}()
        for (term, coefficient) in coefficients(expr, relations; max_terms)
            bound = prepare_parameters === nothing ? resolve_numeric_ket_indices(term, values) :
                    prepared_numeric_ket_term(term)
            components[bound] = get(components, bound, 0) + coefficient
        end
        memo = prepare_parameters !== nothing || precision === Union{} ? nothing :
               CompilationScalarMemo(values, precision)
        for (bound, coefficient) in components
            if prepare_parameters === nothing
                known_numeric_ket_zero(coefficient, values) && continue
            elseif is_additive_zero(coefficient)
                continue
            end
            complete = generators === nothing ||
                generate_numeric_ket_bindings!(bindings, bound, generators, positions,
                                               boundaries, dimensions, native_spaces)
            numeric_ket_projection_zero(bound, bindings) && continue
            check_numeric_ket_dimension(dimensions, max_dims)
            if prepare_parameters !== nothing
                push!(weighted, (bound, coefficient, 0))
                continue
            end
            weight = numeric_ket_weight(coefficient, values, precision, memo)
            iszero(weight) && continue
            complete || throw(ArgumentError("missing numeric ket binding for $(repr(bound))"))
            push!(weighted, (bound, coefficient, weight))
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
    if prepare_parameters !== nothing
        first_native = findfirst(!isnothing, native_spaces)
        backend = compilation_backend(first_native === nothing ? nothing : native_spaces[first_native],
                                      Tuple(native_spaces), shape)
        if direct
            prepared_numeric_ket_term(direct_term)
            vector = numeric_ket_component(direct_term, bindings, layout, shape)
            return prepare_ket_constant(vector, prepare_parameters, scalar, storage, backend, shape;
                                        base_precision=ket_binding_precision(kets, scalar))
        end
        return prepare_bound_ket(weighted, bindings, layout, shape, total, prepare_parameters,
                                 scalar, storage, backend, kets)
    end
    # Try the whole ket first, then resolve only the nonzero expanded components.
    if direct
        result = copy(numeric_ket_component(direct_term, bindings, layout, shape))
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

struct KetNumericalPlan{F}
    evaluate::F
end

(plan::KetNumericalPlan)(values::Tuple) = plan.evaluate(values)

ket_input_precision(values, initial) =
    mapreduce(coefficient_float_type, promote_type, values; init=initial)

function ket_binding_precision(kets, scalar)
    return mapreduce(promote_type, Base.values(kets); init=coefficient_float_type(scalar)) do value
        vector, _ = numeric_ket_binding_data(value)
        coefficient_float_type(eltype(vector))
    end
end

ket_plan_precision(precision) = precision === Union{} ? nothing : precision

function prepare_ket_scale(scalar, parameters)
    scalar === 1 && return nothing
    builder = NumericalScalarBuilder(parameters)
    slot = lower_numerical_scalar!(builder, scalar)
    return (; plan=NumericalScalarPlan(builder), slot)
end

function finish_prepared_ket(result, values, precision, scale, storage, backend, shape)
    if scale !== nothing
        target = promote_type(precision, coefficient_float_type(eltype(result)))
        workspace = evaluate_numerical_scalars(scale.plan, values, ket_plan_precision(target))
        result = workspace[scale.slot] * result
    end
    storage === :dense && (result = Vector(result))
    storage === :sparse && (result = SparseArrays.sparse(result))
    return numeric_ket_wrap(backend, result, shape)
end

function prepare_ket_constant(vector, parameters, scalar, storage, backend, shape;
                              base_precision=coefficient_float_type(scalar))
    data = copy(vector)
    scale = prepare_ket_scale(scalar, parameters)
    return KetNumericalPlan() do values
        precision = ket_input_precision(values, base_precision)
        finish_prepared_ket(copy(data), values, precision, scale, storage, backend, shape)
    end
end

function prepare_enumerated_ket(components, mapped, bindings, dimension, parameters, scalar, storage)
    builder = NumericalScalarBuilder(parameters)
    coordinate_slots = [lower_numerical_scalar!(builder, coefficient)
                        for coefficient in Base.values(components)]
    mapped_slots = [lower_numerical_scalar!(builder, coefficient) for coefficient in Base.values(mapped)]
    indices = collect(keys(components))
    vectors = [bindings[term] for term in keys(mapped)]
    plan = NumericalScalarPlan(builder)
    scale = prepare_ket_scale(scalar, parameters)
    initial = ket_binding_precision(bindings, scalar)
    return KetNumericalPlan() do values
        precision = ket_input_precision(values, initial)
        workspace = evaluate_numerical_scalars(plan, values, ket_plan_precision(precision))
        weights = [checked_compilation_scalar(workspace[slot]) for slot in coordinate_slots]
        result = assemble_ket_coordinates(indices, weights, dimension, precision, storage)
        contributions = Iterators.map(zip(mapped_slots, vectors)) do (slot, vector)
            (checked_compilation_scalar(workspace[slot]), vector)
        end
        result = assemble_numerical_arrays(contributions; initial=result)
        output = finish_prepared_ket(result, values, precision, scale, storage, nothing, (dimension,))
        return storage === :sparse ? SparseArrays.dropzeros!(output) : output
    end
end

function prepare_bound_ket(weighted, bindings, layout, shape, total, parameters, scalar, storage, backend, kets)
    builder = NumericalScalarBuilder(parameters)
    entries = map(weighted) do (term, coefficient, _)
        slot = lower_numerical_scalar!(builder, coefficient)
        vector = numeric_ket_payload(term, bindings, layout, shape; missing_ok=true)
        vector === nothing && return (; slot, vector, precision=Union{}, description=repr(term))
        return (; slot, vector, precision=ket_payload_precision(vector), description="")
    end
    plan = NumericalScalarPlan(builder)
    scale = prepare_ket_scale(scalar, parameters)
    initial = ket_binding_precision(kets, scalar)
    zero_precision = mapreduce(binding -> coefficient_float_type(eltype(binding.vector)), promote_type,
                               Base.values(bindings); init=Union{})
    complex_data = isempty(bindings) || any(binding -> eltype(binding.vector) <: Complex, Base.values(bindings))
    return KetNumericalPlan() do values
        precision = ket_input_precision(values, initial)
        workspace = evaluate_numerical_scalars(plan, values, ket_plan_precision(precision))
        promoted = Dict{Type,Vector{Int}}()
        active = Tuple{Int,Number}[]
        for (index, entry) in pairs(entries)
            weight = checked_compilation_scalar(workspace[entry.slot])
            iszero(weight) && continue
            entry.vector === nothing && throw(ArgumentError("missing numeric ket binding for $(entry.description)"))
            target = promote_type(precision, entry.precision)
            target === precision || push!(get!(Vector{Int}, promoted, target), entry.slot)
            push!(active, (index, weight))
        end
        workspaces = Dict(target => evaluate_numerical_scalars(plan, values, target; slots)
                          for (target, slots) in promoted)
        contributions = Iterators.map(active) do (index, weight)
            entry = entries[index]
            target = promote_type(precision, entry.precision)
            if target !== precision
                weight = checked_compilation_scalar(workspaces[target][entry.slot])
            end
            array = entry.vector isa KetAxisCoordinate ? entry.vector : materialize_ket_vector(entry.vector)
            return weight, array
        end
        result = assemble_numerical_arrays(contributions)
        if result === nothing
            T = promote_type(precision, zero_precision)
            scalar_type = T === Union{} ? ComplexF64 : complex_data ? Complex{T} : T
            result = zeros(scalar_type, total)
        end
        return finish_prepared_ket(result, values, precision, scale, storage, backend, shape)
    end
end
