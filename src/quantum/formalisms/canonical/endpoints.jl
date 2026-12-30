struct LocalQuantumPath
    system::AbstractSpace
    input::Union{Nothing,CanonicalBoundary}
    output::Union{Nothing,CanonicalBoundary}
end

"""Return the systems present in an expression, including those on closed paths."""
quantum_systems(expr::CanonicalExpr) = Set{AbstractSpace}(canonical_expression_systems(expr))
requires_joint_path(expr::CanonicalExpr) = length(canonical_expression_systems(expr)) > 1

function atomic_quantum_paths(value)
    if value isa CanonicalLeaf
        if value.method === ptrace
            return map(boundary -> LocalQuantumPath(boundary.space, boundary, boundary),
                       value.arguments[3])
        end
        role = canonical_role(value)
        role isa ScalarArrowRole && return ()
        role isa Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole} ||
            throw(ArgumentError("a quantum map atom requires a distinguished canonical role"))
        boundary = system_boundary(role)
        input = role isa KetRole ? nothing : boundary
        output = role isa BraRole ? nothing : boundary
        return (LocalQuantumPath(role.system, input, output),)
    end
    canonical_value(value)
    return ()
end

function compose_quantum_path(outer, inner)
    isequal(outer.input, inner.output) ||
        throw(DimensionMismatch("canonical maps must connect the same system and role"))
    return LocalQuantumPath(outer.system, inner.input, outer.output)
end

function add_quantum_path!(paths::Vector{LocalQuantumPath}, path)
    slot = findfirst(inner -> isequal(inner.system, path.system), paths)
    if slot === nothing
        push!(paths, path)
    else
        paths[slot] = compose_quantum_path(path, paths[slot])
    end
    return nothing
end

function add_quantum_path!(paths::Dict, path)
    inner = get(paths, path.system, nothing)
    paths[path.system] = inner === nothing ? path : compose_quantum_path(path, inner)
    return nothing
end

function product_quantum_paths(terms, systems)
    result = length(systems) <= 4 ? LocalQuantumPath[] : Dict{AbstractSpace,LocalQuantumPath}()
    for term in Iterators.reverse(terms), path in local_quantum_paths(term)
        add_quantum_path!(result, path)
    end
    return Tuple(values(result))
end

is_exposed_path(path) = path.input !== nothing || path.output !== nothing

const SmallQuantumArguments = Union{Tuple{},Tuple{Any},Tuple{Any,Any},Tuple{Any,Any,Any}}
canonical_arguments_all(f, arguments::SmallQuantumArguments) = all(f, arguments)
canonical_arguments_any(f, arguments::SmallQuantumArguments) = any(f, arguments)

# Avoid compiling a new traversal for every large operand tuple.
Base.@nospecializeinfer function canonical_arguments_all(f::F, @nospecialize(arguments::Tuple)) where {F}
    for i in 1:length(arguments)
        f(getfield(arguments, i)) || return false
    end
    return true
end

Base.@nospecializeinfer function canonical_arguments_any(f::F, @nospecialize(arguments::Tuple)) where {F}
    for i in 1:length(arguments)
        f(getfield(arguments, i)) && return true
    end
    return false
end

exposed_quantum_paths(term) = filter(is_exposed_path, local_quantum_paths(term))

sum_quantum_paths(terms::SmallQuantumArguments) = sum_quantum_path_endpoints(map(exposed_quantum_paths, terms))

Base.@nospecializeinfer function sum_quantum_paths(@nospecialize(terms::Tuple))
    operands = Vector{Tuple}(undef, length(terms))
    for i in eachindex(operands)
        operands[i] = exposed_quantum_paths(getfield(terms, i))
    end
    return sum_quantum_path_endpoints(operands)
end

function sum_quantum_path_endpoints(operands)
    isempty(operands) && return ()
    if all(paths -> all(path -> path.input !== nothing && isequal(path.input, path.output), paths),
           operands)
        result = Dict{AbstractSpace,LocalQuantumPath}()
        for paths in operands, path in paths
            previous = get(result, path.system, path)
            isequal(previous.input, path.input) ||
                throw(DimensionMismatch("canonical sums require compatible system pairings"))
            result[path.system] = path
        end
        return Tuple(values(result))
    end

    reference = first(operands)
    reference_index = length(reference) <= 4 ? nothing :
        Dict(path.system => (path.input, path.output) for path in reference)
    matching = all(operands) do paths
        if reference_index !== nothing
            return isequal(Dict(path.system => (path.input, path.output) for path in paths),
                           reference_index)
        end
        length(paths) == length(reference) && all(reference) do expected
            any(paths) do path
                isequal(path.system, expected.system) && isequal(path.input, expected.input) &&
                    isequal(path.output, expected.output)
            end
        end
    end
    matching || throw(DimensionMismatch("canonical sums require the same input and output roles"))
    return reference
end

function local_quantum_paths(expr::CanonicalExpr)
    method = expr.method
    if method === identity
        return atomic_quantum_paths(only(expr.arguments))
    elseif method === (*)
        return product_quantum_paths(expr.arguments, canonical_expression_systems(expr))
    elseif method === (+)
        return sum_quantum_paths(expr.arguments)
    elseif method === (-)
        return local_quantum_paths(only(expr.arguments))
    elseif is_operator_function(method)
        return local_quantum_paths(operator_function_operand(expr))
    elseif is_held_binding(method)
        return local_quantum_paths(only(expr.arguments).body)
    elseif method === adjoint
        paths = local_quantum_paths(only(expr.arguments))
        any(is_exposed_path, paths) || return ()
        return map(path -> LocalQuantumPath(path.system, path.output, path.input), paths)
    end
    throw(ArgumentError("unsupported canonical operation"))
end

function quantum_endpoint_data(expr::CanonicalExpr)
    paths = local_quantum_paths(expr)
    inputs = Tuple(path.input for path in paths if path.input !== nothing)
    outputs = Tuple(path.output for path in paths if path.output !== nothing)
    return (; inputs, outputs)
end

function quantum_path_identity(expr, paths, relations)
    all(path -> path.input !== nothing && isequal(path.input, path.output), paths) || return nothing
    isempty(paths) && return CanonicalExpr(1)
    factors = CanonicalExpr[]
    for system in canonical_expression_systems(expr)
        for path in paths
            isequal(path.system, system) || continue
            push!(factors, ordered_identity(path.input, relations))
            break
        end
    end
    return quantum_rebuild(*, factors)
end

"""
    qidentity(expr::QExpr{CanonicalQuantumMechanics})

Return the identity operator on the exposed systems of an endomorphism,
with the same system pairings. Return the canonical scalar one for a
scalar expression. Kets, bras and other non-endomorphisms have no
single identity on both endpoints.
"""
function qidentity(expr::CanonicalExpr)
    paths = exposed_quantum_paths(expr)
    unit = quantum_path_identity(expr, paths, Relations())
    unit === nothing && throw(ArgumentError("qidentity requires a canonical endomorphism or scalar"))
    return isempty(paths) ? unit : retain_joint_scope(unit, expr.algebra)
end

const qeye = qidentity

"""The physical systems on which a canonical expression has exposed inputs."""
domain(expr::CanonicalExpr) =
    Set{AbstractSpace}(boundary.space for boundary in quantum_endpoint_data(expr).inputs)

"""The physical systems on which a canonical expression has exposed outputs."""
codomain(expr::CanonicalExpr) =
    Set{AbstractSpace}(boundary.space for boundary in quantum_endpoint_data(expr).outputs)

function Base.getproperty(expr::CanonicalExpr, name::Symbol)
    name === :domain && return domain(expr)
    name === :codomain && return codomain(expr)
    return getfield(expr, name)
end

function Base.propertynames(::CanonicalExpr, private::Bool=false)
    names = (:method, :arguments, :algebra, :domain, :codomain)
    return private ? (names..., :_systems) : names
end

function continuous_joint_functionals(expr, relations)
    if !requires_joint_path(expr)
        return quantum_role(expr, relations) in (:bra, :scalar)
    elseif expr.method === (*)
        groups = joint_word_groups(expr.arguments)
        groups === nothing && return false
        return all(groups.words) do positions
            continuous_joint_functionals(joint_word(expr.arguments, positions), relations)
        end
    elseif expr.method in ((+), (-))
        return canonical_arguments_all(term -> continuous_joint_functionals(term, relations), expr.arguments)
    elseif expr.method === adjoint
        # A ket has a one-dimensional source and is bounded.
        return isempty(domain(only(expr.arguments)))
    end
    return false
end

function joint_quantum_role(expr::CanonicalExpr, relations::Relations=Relations())
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && return isempty(endpoints.outputs) ? :scalar : :ket
    if isempty(endpoints.outputs)
        return continuous_joint_functionals(expr, relations) ? :bra : :functional
    end
    length(endpoints.inputs) == length(endpoints.outputs) || return :map
    same_systems = if length(endpoints.inputs) <= 4
        all(input -> any(output -> isequal(input.space, output.space), endpoints.outputs),
            endpoints.inputs)
    else
        Set(boundary.space for boundary in endpoints.inputs) ==
            Set(boundary.space for boundary in endpoints.outputs)
    end
    return same_systems ? :operator : :map
end

same_joint_endpoints(before, after) =
    same_joint_endpoint_data(quantum_endpoint_data(before), quantum_endpoint_data(after))

same_joint_endpoint_data(left, right) =
    same_joint_boundaries(left.inputs, right.inputs) && same_joint_boundaries(left.outputs, right.outputs)

same_joint_boundaries(left, right) =
    length(left) == length(right) && all(item -> any(other -> isequal(item, other), right), left)

function named_formal_operator_word(expr)
    if expr.method === identity
        value = only(expr.arguments)
        return value isa Number ||
               (value isa CanonicalLeaf && value.method === identity &&
                canonical_role(value) isa OperatorRole && !has_restricted_domain(value))
    end
    return expr.method in ((+), (*), (-), adjoint) &&
           canonical_arguments_all(named_formal_operator_word, expr.arguments)
end

function bounded_formal_operator_word(expr)
    expr.method === identity || return canonical_arguments_all(bounded_formal_operator_word, expr.arguments)
    value = only(expr.arguments)
    value isa Number && return true
    role = canonical_role(value)
    return isbounded(value; source_pairing=role.pairing, target_pairing=role.pairing)
end

function formal_word_needs_symbolic_adjoint(expr)
    expr.method === identity && return false
    expr.method === adjoint && !bounded_formal_operator_word(only(expr.arguments)) && return true
    return canonical_arguments_any(formal_word_needs_symbolic_adjoint, expr.arguments)
end

symbolic_adjoint_word(expr) = expr.method !== identity && named_formal_operator_word(expr) &&
                             formal_word_needs_symbolic_adjoint(expr)

function single_system_operator_endpoints(expr)
    endpoints = quantum_endpoint_data(expr)
    return length(endpoints.inputs) == length(endpoints.outputs) == 1 &&
           same_joint_boundaries(endpoints.inputs, endpoints.outputs)
end

function quantum_coverage_operand(expr::CanonicalExpr)
    systems = canonical_expression_systems(expr)
    isempty(systems) && return (:scalar, ())
    if expr.method === identity
        value = only(expr.arguments)
        role = canonical_role(value)
        role isa KetRole && return (:ket, systems)
        role isa BraRole && return (:bra, systems)
        return (:operator, systems)
    end

    paths = try
        filter(is_exposed_path, local_quantum_paths(expr))
    catch error
        # Existing endpoint validation diagnoses malformed paths on use.
        error isa Union{DimensionMismatch,ArgumentError} || rethrow()
        return (:other, ())
    end
    isempty(paths) && return (:scalar, ())
    exposed = map(path -> path.system, paths)
    all(path -> path.input === nothing, paths) && return (:ket, exposed)
    all(path -> path.output === nothing, paths) && return (:bra, exposed)
    all(path -> path.input !== nothing && isequal(path.input, path.output), paths) &&
        return (:operator, exposed)
    return (:other, ())
end

function check_quantum_state_coverage(left, right)
    operator, state = right[1] === :operator ? (right, left) : (left, right)
    operator[1] === :operator && state[1] in (:ket, :bra) || return nothing
    missing = filter(system -> !any(isequal(system), state[2]), operator[2])
    isempty(missing) && return nothing
    sites = join(map(display_space_label, missing), ", ")
    noun = length(missing) == 1 ? "system" : "systems"
    throw(DimensionMismatch("$(state[1]) is missing operator $noun $sites"))
end

function validate_quantum_product(left::CanonicalExpr, right::CanonicalExpr)
    a, b = canonical_expression_systems(left), canonical_expression_systems(right)
    (isempty(a) || isempty(b) ||
     length(a) == length(b) == 1 && isequal(only(a), only(b))) && return nothing
    return check_quantum_state_coverage(quantum_coverage_operand(left), quantum_coverage_operand(right))
end

function push_quantum_coverage!(blocks, block)
    role, systems = block
    role === :scalar && return nothing
    if isempty(blocks) || last(blocks)[1] !== role
        push!(blocks, block)
    else
        blocks[end] = (role, unique_declarations((last(blocks)[2]..., systems...)))
    end
    return nothing
end

function combine_quantum_states(left, right)
    left_role, left_systems = left
    right_role, right_systems = right
    left_role in (:ket, :bra) && right_role in (:ket, :bra) || return nothing
    left_role === right_role && return nothing
    left_only = filter(system -> !any(isequal(system), right_systems), left_systems)
    right_only = filter(system -> !any(isequal(system), left_systems), right_systems)
    if left_role === :ket
        return isempty(left_only) && isempty(right_only) ? (:operator, left_systems) : (:other, ())
    end
    isempty(left_only) && isempty(right_only) && return (:scalar, ())
    isempty(left_only) && return (:ket, right_only)
    isempty(right_only) && return (:bra, left_only)
    return (:other, ())
end

# A local operator between two ket factors (or two bra factors) can
# act on the joint state without terminating the state at its position.
function check_quantum_state_regions(blocks)
    index = 1
    while index <= length(blocks)
        role, systems = blocks[index]
        if role in (:ket, :bra)
            last_state = index
            while last_state + 2 <= length(blocks) &&
                  blocks[last_state + 1][1] === :operator && blocks[last_state + 2][1] === role
                last_state += 2
                systems = unique_declarations((systems..., blocks[last_state][2]...))
            end
            state = (role, systems)
            for neighbor in max(1, index - 1):min(length(blocks), last_state + 1)
                check_quantum_state_coverage(blocks[neighbor], state)
            end
            index = last_state
        end
        index += 1
    end
    return nothing
end

function quantum_product_single_system(operands)
    common = nothing
    for operand in operands
        systems = canonical_expression_systems(operand)
        isempty(systems) && continue
        length(systems) == 1 || return false
        system = only(systems)
        common === nothing || isequal(common, system) || return false
        common = system
    end
    return true
end

function validate_quantum_product(first::CanonicalExpr, second::CanonicalExpr,
                                  third::CanonicalExpr, rest::CanonicalExpr...)
    operands = (first, second, third, rest...)
    quantum_product_single_system(operands) && return nothing
    blocks = Tuple{Symbol,Tuple}[]
    for operand in operands
        push_quantum_coverage!(blocks, quantum_coverage_operand(operand))
    end
    exposed = Tuple{Symbol,Tuple}[]
    index = 1
    while index <= length(blocks)
        block = blocks[index]
        if index < length(blocks)
            combined = combine_quantum_states(block, blocks[index + 1])
            if combined !== nothing
                block = combined
                index += 1
            end
        end
        push_quantum_coverage!(exposed, block)
        index += 1
    end
    return check_quantum_state_regions(exposed)
end
