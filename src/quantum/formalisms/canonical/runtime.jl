# Operations on canonical paths without translating them into core maps.
quantum_leaf(expr) = expr.method === identity && only(expr.arguments) isa CanonicalLeaf ?
                     only(expr.arguments) : nothing

identity_operator_atom(value) = false
identity_operator_atom(atom::CanonicalLeaf) =
    canonical_role(atom) isa OperatorRole && !has_restricted_domain(atom) && is_identity_chain(atom)

zero_operator_atom(value) = false
zero_operator_atom(atom::CanonicalLeaf) =
    canonical_role(atom) isa OperatorRole && !has_restricted_domain(atom) && atom.method === zero

# Imported leaves keep their original realization. Metadata queries use
# an atom view so a core property proof cannot trigger a new realization.
runtime_leaf(atom::CanonicalAtom) = atom
runtime_leaf(map::Map) =
    prepared_canonical_atom(map.method, map.arguments, map.space, map.signature, map.properties)

runtime_leaf_permitted(leaf, property, relations) =
    assumes(relations, leaf, property) || permitted(runtime_leaf(leaf), property, relations)

function quantum_linear_path(expr, relations)
    is_held_binding(expr.method) && return quantum_linear_path(only(expr.arguments).body, relations)
    if expr.method === identity
        atom = only(expr.arguments)
        return atom isa CanonicalLeaf ? islinear(atom, ComplexField(), relations) :
               atom isa ScalarValue && belongs(atom, ComplexField(), relations)
    end
    expr.method in ((+), (*), (-), adjoint) || return false
    return all(term -> quantum_linear_path(term, relations), expr.arguments)
end

function quantum_bounded_path(expr, relations)
    if !isempty(relations.assumptions)
        for declaration in relations.assumptions
            property = declaration.property
            property.predicate === :bounded || continue
            assumes_quantum_expression(expr, property, relations) || continue
            if length(property.parameters) == 3
                endpoints = quantum_endpoint_data(expr)
                length(endpoints.inputs) <= 1 && length(endpoints.outputs) <= 1 || continue
                source = isempty(endpoints.inputs) ? unit_boundary() : only(endpoints.inputs)
                target = isempty(endpoints.outputs) ? unit_boundary() : only(endpoints.outputs)
                _, p, q = property.parameters
                isequal((p, q), (source.pairing, target.pairing)) || continue
            end
            return full_quantum_operator_domain(expr)
        end
    end
    if expr.method === identity
        atom = only(expr.arguments)
        atom isa CanonicalLeaf || return atom isa ScalarValue
        role = canonical_role(atom)
        role isa Union{OperatorRole,RestrictedOperatorRole,KetRole,BraRole} || return false
        unit = pairing_data(ComplexField())
        source = role isa KetRole ? unit : role.pairing
        target = role isa BraRole ? unit : role.pairing
        return !has_restricted_domain(atom) && isbounded(runtime_leaf(atom), relations;
            source_pairing=source, target_pairing=target)
    elseif expr.method === adjoint
        operand = only(expr.arguments)
        endpoints = quantum_endpoint_data(operand)
        return isempty(endpoints.inputs) || quantum_bounded_path(operand, relations)
    end
    expr.method in ((+), (*), (-)) || return false
    return all(term -> quantum_bounded_path(term, relations), expr.arguments)
end

function unresolved_operator_adjoint(expr, relations)
    expr.method === identity && return false
    if expr.method === adjoint && named_formal_operator_word(only(expr.arguments))
        operand = only(expr.arguments)
        !declared_mode_ladder(operand) && !quantum_bounded_path(operand, relations) && return true
    end
    return any(term -> term isa CanonicalExpr && unresolved_operator_adjoint(term, relations),
               expr.arguments)
end

function quantum_path_space(expr, relations; check_continuity=true)
    leaf = quantum_leaf(expr)
    leaf === nothing || return leaf.space
    endpoints = quantum_endpoint_data(expr)
    length(endpoints.inputs) <= 1 && length(endpoints.outputs) <= 1 || return nothing
    isempty(endpoints.inputs) && isempty(endpoints.outputs) && return nothing
    if isempty(endpoints.inputs)
        target = only(endpoints.outputs)
        return canonical_ket_space(target.space, target.pairing)
    elseif isempty(endpoints.outputs)
        source = only(endpoints.inputs)
        if check_continuity && quantum_bounded_path(expr, relations)
            return canonical_bra_space(source.space, source.pairing)
        end
        return Hom(ComplexField(), source.space, ComplexField())
    end
    source, target = only(endpoints.inputs), only(endpoints.outputs)
    isequal(source, target) || return nothing
    full_quantum_operator_domain(expr) || return nothing
    return canonical_operator_space(target.space, target.pairing)
end

add_quantum_scalars(left, right, relations) = vector_sum(ComplexField(), left, right)
negate_quantum_scalar(value, relations) = vector_negative(ComplexField(), value)
function multiply_quantum_scalars(left, right, relations)
    field = ComplexField()
    is_scalar_unit(left) && return right
    is_scalar_unit(right) && return left
    if left isa Point && right isa Point &&
       (isequal(left, conjugated_scalar(right, relations)) ||
        isequal(right, conjugated_scalar(left, relations))) &&
       (unit_modulus(left, relations) || unit_modulus(right, relations))
        return 1
    end
    if right isa Point && right.method === (*) && isequal(right.space, field)
        coefficient, value, action = scale_components(right)
        if isequal(action, field)
            weight = multiply_quantum_scalars(left, coefficient, relations)
            return scaled_vector(field, weight, value, field, relations)
        end
    end
    isequal(left, -1) && return vector_negative(field, right)
    left isa ScalarQuotient && (left = guarded_divide(left, relations))
    return scaled_vector(field, left, right, field, relations)
end

function native_application(atom::CanonicalLeaf, value, relations)
    target = codomain(atom)
    is_function_space(target) && return nothing
    input = normalize_argument(domain(atom), value, relations)
    if (is_identity_chain(atom) || is_additive_zero(atom)) &&
       belongs(input, domain(atom), relations) && isempty(domain_conditions(atom, relations)) &&
       isempty(domain_conditions(input, relations))
        return is_identity_chain(atom) ? input : zero(target)
    end
    return Point(evaluate, (atom, input), target, ())
end

function canonical_ket_vector(expr, relations)
    endpoints = quantum_endpoint_data(expr)
    isempty(endpoints.inputs) && length(endpoints.outputs) == 1 || return nothing
    target = only(endpoints.outputs).space
    if expr.method === identity
        atom = quantum_leaf(expr)
        atom === nothing && return nothing
        atom.method === ket_from_vector && return only(atom.arguments)
        return native_application(atom, 1, relations)
    elseif expr.method === (+)
        parts = map(term -> canonical_ket_vector(term, relations), expr.arguments)
        any(isnothing, parts) && return nothing
        return foldl((x, y) -> vector_sum(target, x, y), parts)
    elseif expr.method === (-)
        value = canonical_ket_vector(only(expr.arguments), relations)
        return value === nothing ? nothing : vector_negative(target, value)
    elseif expr.method === (*)
        current, coefficient = nothing, 1
        for factor in Iterators.reverse(expr.arguments)
            paths = quantum_endpoint_data(factor)
            if isempty(paths.inputs) && isempty(paths.outputs)
                value = quantum_scalar_value(factor, relations)
                value isa ScalarValue || return nothing
                coefficient = multiply_quantum_scalars(value, coefficient, relations)
            elseif current === nothing && isempty(paths.inputs)
                current = canonical_ket_vector(factor, relations)
                current === nothing && return nothing
            elseif current !== nothing
                atom = quantum_leaf(factor)
                atom === nothing && return nothing
                current = native_application(atom, current, relations)
                current === nothing && return nothing
            else
                return nothing
            end
        end
        current === nothing && return nothing
        return scaled_vector(target, coefficient, current, ComplexField(), relations)
    end
    return nothing
end

function native_pairing(left, right, system, pairing, relations)
    field = pairing.field
    if left isa Number && right isa Number
        return conj(left) * right
    elseif is_additive_zero(left) || is_additive_zero(right)
        return zero(field)
    end
    basis = basis_pairing_value(left, right, system, pairing)
    basis === nothing || return basis

    lscale, rscale = block_scale(left, field), block_scale(right, field)
    if lscale !== nothing || rscale !== nothing
        a, lhs = lscale === nothing ? (1, left) : lscale
        b, rhs = rscale === nothing ? (1, right) : rscale
        weight = multiply_quantum_scalars(conjugated_scalar(a, relations), b, relations)
        return multiply_quantum_scalars(weight, native_pairing(lhs, rhs, system, pairing, relations),
                                        relations)
    end
    for (index, vector) in pairs((left, right))
        vector isa Point || continue
        if vector.method === (+)
            values = map(vector.arguments) do term
                lhs, rhs = Base.setindex((left, right), term, index)
                native_pairing(lhs, rhs, system, pairing, relations)
            end
            return foldl((x, y) -> add_quantum_scalars(x, y, relations), values)
        elseif vector.method === (-)
            lhs, rhs = Base.setindex((left, right), only(vector.arguments), index)
            return negate_quantum_scalar(native_pairing(lhs, rhs, system, pairing, relations), relations)
        end
    end

    return related_quantum_scalar(native_pairing_subject(left, right, system, pairing, relations), relations)
end

function native_pairing_subject(left, right, system, pairing, relations)
    field = pairing.field
    # Same immutable application data as the explicit realization, with a
    # pairing description in place of its core map.
    signature = native_field_kind(field) === :real ?
        Signature((system, system); field, linear=(1, 2)) :
        Signature((system, system); field, conjugate_linear=(1,), linear=(2,))
    pairing_atom = prepared_canonical_atom(inner_product, pairing_arguments(system, pairing),
                                           Maps(system × system, field), signature)
    return native_application(pairing_atom, (left, right), relations)
end

function native_local_scalar_product(expr, relations)
    scale = 1
    factors = CanonicalExpr[]
    for term in expr.arguments
        endpoints = quantum_endpoint_data(term)
        if isempty(endpoints.inputs) && isempty(endpoints.outputs)
            value = quantum_scalar_value(term, relations)
            value isa ScalarValue || return expr
            scale = multiply_quantum_scalars(value, scale, relations)
        else
            push!(factors, term)
        end
    end
    isempty(factors) && return scale
    bra = first(factors)
    if bra.method === adjoint && isempty(domain(only(bra.arguments)))
        stop = 1
        while stop < length(factors)-1
            operand = factors[stop+1]
            operand.method === adjoint && full_quantum_operator_domain(only(operand.arguments)) ||
                break
            stop += 1
        end
        lhs = quantum_rebuild(*, map(term -> only(term.arguments), reverse(factors[1:stop])))
        rhs = quantum_rebuild(*, factors[stop+1:end])
        lvalue, rvalue = canonical_ket_vector(lhs, relations), canonical_ket_vector(rhs, relations)
        (lvalue === nothing || rvalue === nothing) && return expr
        target = only(quantum_endpoint_data(lhs).outputs)
        if isequal(lhs, rhs) && quantum_structural_property(lhs, Normalized(), relations)
            return scale
        end
        return multiply_quantum_scalars(scale,
            native_pairing(lvalue, rvalue, target.space, target.pairing, relations), relations)
    end
    bra_atom = quantum_leaf(bra)
    bra_atom === nothing && return expr
    vector = canonical_ket_vector(quantum_rebuild(*, factors[2:end]), relations)
    vector === nothing && return expr
    value = native_application(bra_atom, vector, relations)
    return value === nothing ? expr : multiply_quantum_scalars(scale, value, relations)
end

# Core Point rewriting can encounter these native application operands.
# Rebuilding such a point uses its defining operation without realizing a map.
function evaluate(atom::CanonicalAtom, value, relations::Relations=Relations())
    input = normalize_argument(domain(atom), value, relations)
    requirement = Assumption(input, Membership(domain(atom)))
    status = condition_status(requirement, relations)
    status === Contradicted && throw(ArgumentError("evaluation domain requirements are contradicted"))
    status === Established && isempty(domain_conditions(atom, relations)) &&
        isempty(domain_conditions(input, relations)) || return native_application(atom, input, relations)
    if atom.method === inner_product
        system = first(atom.arguments)
        pairing = pairing_data(system, Base.tail(atom.arguments)...)
        if input isa Point && input.method === productpoint
            return native_pairing(input.arguments..., system, pairing, relations)
        end
    elseif atom.method === ket_from_vector
        return scaled_vector(codomain(atom), value, only(atom.arguments), ComplexField(), relations)
    end
    return native_application(atom, value, relations)
end

# This subject represents a complete ket word whose native vector is held.
function canonical_vector_subject end

function restricted_product_conditions(expr, relations)
    expr.method === (*) || return ()
    guards = Assumption[]
    for (index, term) in pairs(expr.arguments)
        leaf = quantum_leaf(term)
        leaf === nothing && continue
        has_restricted_domain(leaf) || continue
        system = canonical_role(leaf).system
        suffix = filter(expr.arguments[index+1:end]) do factor
            any(isequal(system), canonical_expression_systems(factor))
        end
        isempty(suffix) && continue
        state = quantum_rebuild(*, suffix)
        isempty(domain(state)) ||
            throw(DimensionMismatch("a restricted map cannot compose on a full-system operator output"))
        vector = canonical_ket_vector(state, relations)
        if vector === nothing
            vector = Point(canonical_vector_subject, (state,), system, ())
        end
        requirement = Assumption(vector, Membership(domain(leaf)))
        status = condition_status(requirement, relations)
        status === Contradicted && throw(ArgumentError("a domain requirement is contradicted"))
        status === Unresolved && push!(guards, requirement)
    end
    return Tuple(guards)
end
