"""Construct a formal exponential of a canonical operator."""
Base.exp(argument::CanonicalExpr) = operator_function_node(exp, argument)

operator_taylor_degrees(::typeof(exp), order) = 0:order
operator_taylor_coefficient(::typeof(exp), degree) = operator_taylor_weight(1, degree)

const EXPONENTIAL_CLOSURE_TERMS = 256

function exponential_node(expr)
    expr.method === exp && return expr
    expr.method === adjoint || return nothing
    operand = only(expr.arguments)
    return operand.method === exp ? operand : nothing
end

function contains_exponential_pair(expr)
    expr.method === identity && return false
    expr.method === (*) &&
        count(term -> exponential_node(term) !== nothing, expr.arguments) >= 2 && return true
    return any(term -> term isa CanonicalExpr && contains_exponential_pair(term), expr.arguments)
end

function exponential_scalar_domains(expr, relations)
    if expr.method === identity
        value = only(expr.arguments)
        return !(value isa Number) || supported_scalar_tree(value, relations)
    end
    return all(term -> exponential_scalar_domains(term, relations), expr.arguments)
end

function exponential_formal_operand(expr, scope, relations)
    return full_quantum_operator_domain(expr) &&
           declared_formal_expansion_word(expr, scope, relations) &&
           isempty(formal_operator_conditions(expr, relations)) &&
           exponential_scalar_domains(expr, relations)
end

function bounded_exponential_operand(expr, scope, relations)
    if expr.method === identity
        value = only(expr.arguments)
        value isa CanonicalLeaf || return exponential_formal_operand(expr, scope, relations)
        role = canonical_role(value.space)
        return role isa OperatorRole && !has_restricted_domain(value) &&
               isempty(domain_conditions(value, relations)) &&
               contraction_adjoint_ready(value, role, relations)
    end
    return expr.method in ((+), (*), (-), adjoint) &&
           all(term -> bounded_exponential_operand(term, scope, relations), expr.arguments)
end

function exponential_unitary_property(expr, node, relations)
    generator = only(node.arguments)
    bounded_exponential_operand(generator, expr.algebra, relations) || return false
    if !isempty(relations.assumptions)
        related = (expr, node, adjoint(expr))
        any(value -> assumes(relations, value, Not(Unitary())), related) && return false
        any(value -> assumes(relations, value, Unitary()), related) && return true
    end
    return exponential_antihermitian(generator, expr.algebra, relations)
end

function exponential_proof(f)
    try
        return f()
    catch error
        error isa ClosureStop || rethrow()
        return nothing
    end
end

function opposite_exponential_weights(a, b, relations)
    if a isa Complex || b isa Complex
        return opposite_exponential_weights(real(a), real(b), relations) &&
               opposite_exponential_weights(imag(a), imag(b), relations)
    end
    x, y = scalar_raw(a), scalar_raw(b)
    if scalar_call_is(x, /) && scalar_call_is(y, /)
        numerator, denominator = SymbolicUtils.arguments(x)
        opposite, other = SymbolicUtils.arguments(y)
        if isequal(denominator, other) && exact_scalar_nonzero(denominator, relations) === Established
            return opposite_exponential_weights(Symbolics.wrap(numerator), Symbolics.wrap(opposite), relations)
        end
    end
    return is_additive_zero(reduce_exact_scalar(a + b, relations))
end

function opposite_exponential_generators(S, inverse, relations, max_terms)
    (same_rewrite_order(S, -inverse) || same_rewrite_order(inverse, -S)) && return true
    a, left = ordered_weight_and_word(S, relations)
    b, right = ordered_weight_and_word(inverse, relations)
    if length(left) == length(right) &&
       all(same_rewrite_order(x, y) for (x, y) in zip(left, right)) &&
       opposite_exponential_weights(a, b, relations)
        return true
    end
    proof = exponential_proof() do
        ctx = canonical_closure_context(S, inverse, relations, max_terms)
        ctx !== nothing && closure_zero(ctx, S + inverse)
    end
    return proof === true
end

function exponential_antihermitian(S, scope, relations, max_terms=EXPONENTIAL_CLOSURE_TERMS)
    exponential_formal_operand(S, scope, relations) || return false
    dual = adjoint(retain_joint_scope(S, scope))
    exponential_formal_operand(dual, scope, relations) || return false
    return opposite_exponential_generators(S, dual, relations, max_terms)
end

function exponential_generator(expr, scope, relations, max_terms)
    node = exponential_node(expr)
    node === nothing && return nothing
    S = retain_joint_scope(only(node.arguments), scope)
    exponential_formal_operand(S, scope, relations) || return nothing
    expr.method === exp && return S
    exponential_antihermitian(S, scope, relations, max_terms) || return nothing
    return -S
end

function exponential_eigen_action(ctx, S, A, relations)
    weight = closure_eigenvalue(ctx, S, A)
    weight === nothing && return nothing
    isempty(domain_conditions(weight, relations)) || return nothing
    return is_additive_zero(weight) ? A : exact_scalar_call(exp, weight) * A
end

function exponential_closed_action(ctx, S, A)
    max_terms = ctx.work.remaining
    max_terms > 0 || throw(ClosureStop(:max_terms))
    closure = closure_search(ctx, S, A; max_steps=max_terms, max_terms)
    coordinates = closure_exponential_action(ctx, closure; max_terms=ctx.work.remaining)
    coordinates === nothing && return nothing
    return closure_reconstruct(ctx, closure.operators, coordinates)
end

function exponential_disjoint_factors(ctx, S, A)
    A.method === (*) || return nothing
    systems = Set{Any}()
    count = 0
    for factor in A.arguments
        support = canonical_expression_systems(factor)
        isempty(support) && continue
        any(in(systems), support) && return nothing
        union!(systems, support)
        count += 1
    end
    count > 1 || return nothing
    for (_, word) in closure_terms(ctx, S)
        isempty(word.factors) && continue
        length(canonical_expression_systems(closure_operator(ctx, word))) == 1 || return nothing
    end
    return A.arguments
end

function exponential_conjugated_middle(S, A, relations, max_terms, work)
    ctx = canonical_closure_context(S, A, relations, max_terms; work)
    ctx === nothing && return nothing
    result = exponential_eigen_action(ctx, S, A, relations)
    result === nothing || return result
    if A.method === (+)
        terms = CanonicalExpr[]
        for term in A.arguments
            result = exponential_proof(() -> exponential_eigen_action(ctx, S, term, relations))
            result === nothing && break
            push!(terms, result)
        end
        length(terms) == length(A.arguments) && return ordered_sum(terms, A.algebra)
    end
    factors = exponential_disjoint_factors(ctx, S, A)
    if factors !== nothing
        # Conjugation preserves products. A disjoint product avoids building a
        # joint coefficient space for independently evolving factors.
        images = CanonicalExpr[]
        for factor in factors
            result = if scalar_weight_syntax(factor)
                factor
            else
                exponential_eigen_action(ctx, S, factor, relations)
            end
            result === nothing && (result = exponential_closed_action(ctx, S, factor))
            result === nothing && return nothing
            push!(images, result)
        end
        product = quantum_rebuild(*, Tuple(images))
        count_transition_expansion!(ctx, product, ctx.work.remaining, 0)
        return product
    end
    return exponential_closed_action(ctx, S, A)
end

function exponential_complete_support(result, original, scope, relations)
    full = quantum_endpoint_data(original).inputs
    actual = quantum_endpoint_data(result).inputs
    missing = filter(boundary -> !any(isequal(boundary), actual), full)
    isempty(missing) && return result
    identities = map(boundary -> ordered_identity(boundary, relations), missing)
    return retain_joint_scope(quantum_rebuild(*, (result, identities...)), scope)
end

function reduce_exponential_pair(terms, left, right, scope, relations, max_terms, work)
    return exponential_proof() do
        S = exponential_generator(terms[left], scope, relations, max_terms)
        S === nothing && return nothing
        inverse = exponential_generator(terms[right], scope, relations, max_terms)
        inverse === nothing && return nothing
        same_joint_endpoints(S, inverse) || return nothing
        opposite_exponential_generators(S, inverse, relations, max_terms) || return nothing

        original = quantum_rebuild(*, terms[left:right])
        inputs, outputs = quantum_endpoint_data(original)
        same_joint_boundaries(inputs, outputs) || return nothing
        result = if right == left + 1
            operator_function_identity(S)
        else
            A = retain_joint_scope(quantum_rebuild(*, terms[left+1:right-1]), scope)
            exponential_formal_operand(A, scope, relations) || return nothing
            scalar_weight_syntax(A) ? A : exponential_conjugated_middle(S, A, relations, max_terms, work)
        end
        result === nothing && return nothing
        result = exponential_complete_support(result, original, scope, relations)
        same_joint_endpoints(original, result) && exponential_formal_operand(result, scope, relations) ||
            return nothing
        return quantum_rebuild(*, (terms[1:left-1]..., result, terms[right+1:end]...))
    end
end

function reduce_exponential_conjugation(expr, scope, relations, remaining)
    terms = expr.arguments
    count(term -> exponential_node(term) !== nothing, terms) >= 2 || return nothing
    positions = findall(term -> exponential_node(term) !== nothing, terms)
    available = max(1, min(remaining[], EXPONENTIAL_CLOSURE_TERMS))
    work = ClosureWork(available)
    attempts = min(available, 16)
    for right in 2:length(positions), left in (right-1):-1:1
        candidate = reduce_exponential_pair(terms, positions[left], positions[right],
                                            scope, relations, available, work)
        candidate === nothing || return candidate
        attempts -= 1
        attempts > 0 || return nothing
    end
    return nothing
end
