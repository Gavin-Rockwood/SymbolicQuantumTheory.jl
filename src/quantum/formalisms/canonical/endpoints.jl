struct LocalQuantumPath
    system::AbstractSpace
    input::Union{Nothing,CanonicalBoundary}
    output::Union{Nothing,CanonicalBoundary}
end

"""Return the systems present in an expression, including those on closed paths."""
quantum_systems(expr::CanonicalExpr) = Set{AbstractSpace}(canonical_expression_systems(expr))
requires_joint_path(expr::CanonicalExpr) = length(canonical_expression_systems(expr)) > 1

function atomic_quantum_paths(value)
    if value isa Map
        if value.method === ptrace
            return map(boundary -> LocalQuantumPath(boundary.space, boundary, boundary),
                       value.arguments[3])
        end
        role = canonical_role(value.space)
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

function sum_quantum_paths(terms)
    operands = map(term -> filter(is_exposed_path, local_quantum_paths(term)), terms)
    isempty(operands) && return ()
    if all(paths -> !isempty(paths) &&
                    all(path -> path.input !== nothing && isequal(path.input, path.output), paths),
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
        return all(term -> continuous_joint_functionals(term, relations), expr.arguments)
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

function same_joint_endpoints(before, after)
    left, right = quantum_endpoint_data(before), quantum_endpoint_data(after)
    return same_joint_boundaries(left.inputs, right.inputs) &&
           same_joint_boundaries(left.outputs, right.outputs)
end

same_joint_boundaries(left, right) =
    length(left) == length(right) && all(item -> any(other -> isequal(item, other), right), left)
