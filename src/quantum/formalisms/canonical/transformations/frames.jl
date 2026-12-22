function check_frame_operators(A, B)
    left, right = map((A, B)) do expression
        endpoints = quantum_endpoint_data(expression)
        !isempty(endpoints.inputs) && same_joint_boundaries(endpoints.inputs, endpoints.outputs) ||
            throw(ArgumentError("a frame transformation requires endomorphisms"))
        return endpoints.inputs
    end
    for a in left, b in right
        isequal(a.space, b.space) && !isequal(a, b) &&
            throw(DimensionMismatch("frame operators must agree on shared system pairings"))
    end
    return nothing
end

# Validate a derivative containing a held exponential without realizing the
# exponential as a map. Other derivative expressions use the ordinary checks.
function frame_exponential_path(expr, scope, relations)
    node = exponential_node(expr)
    if node !== nothing
        S = only(node.arguments)
        return bounded_exponential_operand(S, scope, relations)
    elseif expr.method in ((+), (*), (-))
        return all(term -> frame_exponential_path(term, scope, relations), expr.arguments)
    elseif expr.method === identity
        return exponential_formal_operand(expr, scope, relations)
    end
    return total_quantum_path_syntax(expr, relations)
end

"""
    transform(A, W; relations=Relations())

Return the exact change of frame `W' * A * W`. The operands must have
compatible pairings on shared systems, and `W` must be unitary under
`relations`. Canonical composition supplies identities on spectator systems.
"""
function transform(A::CanonicalExpr, W::CanonicalExpr; relations::Relations=Relations())
    check_frame_operators(A, W)
    satisfies(W, Unitary(), relations) ||
        throw(ArgumentError("the change of frame requires an established unitary"))
    return W' * A * W
end

"""
    frame_transform(H, W; derivative=nothing, hbar=1, relations=Relations())

Return the Hamiltonian in the frame where `φ = W' * ψ`. Supply the time
derivative of `W` explicitly as `derivative` to include the connection
term `-im * hbar * W' * derivative`. Omitting it selects a static frame.
The derivative must be defined on the same full space as `W`. The caller
is responsible for computing the derivative of the chosen unitary path.
"""
function frame_transform(H::CanonicalExpr, W::CanonicalExpr;
                         derivative::Union{Nothing,CanonicalExpr}=nothing,
                         hbar=1, relations::Relations=Relations())
    rotated = transform(H, W; relations)
    derivative === nothing && return rotated
    same_joint_endpoints(W, derivative) ||
        throw(DimensionMismatch("the derivative must have the same endpoints as the unitary"))
    isequal(W, derivative) &&
        throw(ArgumentError("a unitary cannot be its own time derivative"))
    if !total_quantum_path_syntax(derivative, relations)
        full_domain = if contains_operator_function(derivative)
            frame_exponential_path(derivative, derivative.algebra, relations)
        else
            full_quantum_operator_domain(derivative) &&
                isempty(joint_domain_conditions(derivative, relations))
        end
        full_domain ||
            throw(ArgumentError("the frame derivative requires a full domain"))
    end
    hbar isa ScalarValue && belongs(hbar, RealField(), relations) ||
        throw(ArgumentError("hbar must be a real scalar"))
    return rotated - im * QExpr(hbar) * W' * derivative
end

"""
    lie_transform(A, S; order, max_terms=4096)

Build the truncation of `exp(S) * A * exp(-S)` through `order` occurrences
of `S`. The `n`th term is the `n`-fold commutator with `S` on the left,
divided by `n!`. The operands must agree on their shared system pairings.
The generator may be any compatible endomorphism. Factorials use exact
checked `Int128` arithmetic through order 33. The `max_terms` limit applies
to the number of terms before collecting like words.
"""
function lie_transform(A::CanonicalExpr, S::CanonicalExpr;
                       order::Integer, max_terms::Integer=4096)
    0 <= order <= 33 || throw(ArgumentError("the Lie expansion order must be between 0 and 33"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    check_frame_operators(A, S)
    merge_quantum_algebra(A.algebra, S.algebra)
    order == 0 && return A
    term_count = expansion_term_count(A, max_terms)
    remaining = max_terms - term_count
    generator_count = expansion_term_count(S, max_terms)
    for _ in 1:order
        term_count <= div(div(remaining, 2), generator_count) ||
            throw(ArgumentError("the Lie expansion exceeds max_terms"))
        term_count *= 2 * generator_count
        remaining -= term_count
    end
    result = A
    term = A
    factorial_weight = Int128(1)
    for n in 1:order
        term = commutator(S, term)
        factorial_weight = Base.checked_mul(factorial_weight, Int128(n))
        result += n == 1 ? term : (1 // factorial_weight) * term
    end
    return result
end

function standard_frame_coefficient(value, relations)
    value === nothing && return true
    try
        return transition_validate(transition_adjoints(value), relations)
    catch error
        error isa ArgumentError || rethrow()
        return false
    end
end

function frame_coefficient_zero(expr, relations, degree; max_terms, max_steps)
    max_steps > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
    context = _transition_context(expr, relations, min(max_terms, max_steps))
    if standard_frame_coefficient(expr, context.relations)
        try
            _transition_zero(context, expr, degree) && return true
        catch error
            if error isa ArgumentError && max_steps < max_terms && occursin("max_terms", error.msg)
                throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
            end
            rethrow()
        end
    end
    reduced = simplify(expr, relations; max_steps)
    expanded = expand(reduced, relations; max_terms)
    collected = collect_coefficients(expanded, relations)
    result = simplify(collected, relations; max_steps)
    return result.method === identity && is_additive_zero(only(result.arguments))
end

function check_frame_generator(S, relations, max_terms, max_steps)
    for (index, value) in enumerate(S)
        value === nothing && continue
        degree = index - 1
        check = degree == 0 ? value : value + value'
        try
            frame_coefficient_zero(check, relations, degree; max_terms, max_steps) && continue
        catch error
            if error isa ArgumentError &&
               (occursin("step limit", error.msg) || occursin("max_terms", error.msg))
                throw(ArgumentError("frame generator at degree $degree: $(error.msg)"))
            end
            rethrow()
        end
        message = degree == 0 ? "the generator must have zero constant coefficient" :
                  "the generator must be anti-Hermitian at degree $degree"
        throw(ArgumentError(message))
    end
end

function expand_generator_frame(A, S, dS, template, order, hbar, relations, max_terms, max_steps)
    scope = quantum_rewrite_relations(template, relations)
    values = (A..., S..., (dS === nothing ? () : dS)...)
    if hbar isa Number && all(value -> standard_frame_coefficient(value, scope), values)
        boundaries = quantum_endpoint_data(template).inputs
        identity_frame = foldl(*, (ordered_identity(boundary, scope) for boundary in boundaries))
        identity_frame = retain_joint_scope(identity_frame, template.algebra)
        context = _transition_context(identity_frame, scope, min(max_terms, max_steps))
        function normalize(value, degree)
            terms = transition_terms(context, value, degree)
            return isempty(terms) ? nothing : transition_assemble(context, terms)
        end
        normalized(series, first_degree) = ntuple(length(series)) do i
            value = series[i]
            return value === nothing ? nothing : normalize(value, i + first_degree - 1)
        end
        bracket(left, right, degree) = _transition_bracket(context, left, right, degree)
        try
            return frame_coefficients(normalized(A, 0), normalized(S, 1), order, bracket;
                                      derivative=dS === nothing ? nothing : normalized(dS, 1),
                                      hbar, normalize, max_terms, degree_bracket=true)
        catch error
            if error isa ArgumentError && max_steps < max_terms && occursin("algebraic SW expansion", error.msg)
                throw(ArgumentError(replace(error.msg, "algebraic SW expansion exceeds max_terms" =>
                                                       "frame expansion exceeds max_steps")))
            end
            rethrow()
        end
    end
    return frame_coefficients(A, S, order, commutator; derivative=dS, hbar, max_terms)
end

function generator_frame(A, generator, parameter, order, time, derivative, hbar, relations,
                         max_terms, max_steps)
    check_frame_order(order, max_terms)
    algebra_step_budget(max_steps)
    check_frame_operators(A, generator)
    template = 0 * A + 0 * generator
    S = frame_polynomial(generator, parameter, order; relations, max_terms)
    check_frame_generator(S, relations, max_terms, max_steps)
    dS = if derivative === nothing
        time === nothing ? nothing : ntuple(order) do degree
            value = S[degree + 1]
            value !== nothing && frame_depends(value, time) ?
                frame_derivative(value, time, relations; max_terms, degree) : nothing
        end
    else
        same_joint_endpoints(generator, derivative) ||
            throw(DimensionMismatch("the derivative must have the same endpoints as the generator"))
        template += 0 * derivative
        coefficients = frame_polynomial(derivative, parameter, order; relations, max_terms)
        check_frame_generator(coefficients, relations, max_terms, max_steps)
        Base.tail(coefficients)
    end
    coefficients = frame_polynomial(A, parameter, order; relations, max_terms)
    transformed = expand_generator_frame(coefficients, Base.tail(S), dS, template, order, hbar,
                                         relations, max_terms, max_steps)
    return frame_reconstruct(transformed, parameter, template; relations)
end

function exact_generator_frame(A, S, time, derivative, hbar, relations, max_terms, max_steps)
    check_closure_limits(max_steps, max_terms)
    algebra_step_budget(max_steps)
    max_steps > 0 || throw(ArgumentError("the quantum algebra rewrite step limit was exceeded"))
    check_frame_operators(A, S)
    scope = merge_quantum_algebra(A.algebra, S.algebra)
    budget = min(max_terms, max_steps)
    exponential_antihermitian(S, scope, relations, budget) ||
        throw(ArgumentError("the exact frame generator must be anti-Hermitian with an established domain"))
    time !== nothing && derivative !== nothing &&
        throw(ArgumentError("supply either time or the generator derivative"))
    hbar isa ScalarValue && belongs(hbar, RealField(), relations) &&
        isempty(domain_conditions(hbar, relations)) &&
        (!(hbar isa Number) || ((!is_concrete_scalar(hbar) || isfinite(hbar)) &&
                              supported_scalar_tree(hbar, relations))) ||
        throw(ArgumentError("hbar must be a real scalar with an established domain"))
    if time !== nothing
        check_frame_variable(time, "time", relations)
        frame_depends(hbar, time) && throw(ArgumentError("hbar must be independent of time"))
        derivative = frame_derivative(S, time, relations; max_terms=budget)
    end
    rotated = exp(S) * A * exp(-S)
    if derivative !== nothing
        same_joint_endpoints(S, derivative) ||
            throw(DimensionMismatch("the derivative must have the same endpoints as the generator"))
        scope = merge_quantum_algebra(scope, derivative.algebra)
        exponential_antihermitian(derivative, scope, relations, budget) ||
            throw(ArgumentError("the generator derivative must be anti-Hermitian with an established domain"))
        commuting = exponential_proof() do
            ctx = canonical_closure_context(S, derivative, relations, budget)
            closure_zero(ctx, closure_bracket(ctx, S, derivative))
        end
        commuting === true || throw(ArgumentError(
            "the exact generator frame requires a proved [generator, derivative] = 0. " *
            "Supply parameter and order for the perturbative frame or use the positional unitary API with its explicit derivative."))
        rotated += frame_connection(derivative, hbar)
    end
    return simplify(rotated, relations; max_steps=budget)
end

"""
    transform(A; generator, relations=Relations(), max_terms=4096, max_steps=1000)
    transform(A; generator, parameter, order, relations=Relations(), max_terms=4096, max_steps=1000)

Conjugate `A` by `exp(generator)` for a formal anti-Hermitian generator.
Supplying `parameter` and `order` selects a formal expansion through
total degree `order` in the real symbolic variable `parameter`. Its
generator starts at positive degree and is anti-Hermitian through the
retained degree. `max_terms` and `max_steps` bound the algebra work.
"""
function transform(A::CanonicalExpr; generator::CanonicalExpr, parameter=nothing,
                   order::Union{Nothing,Integer}=nothing,
                   relations::Relations=Relations(), max_terms::Integer=4096,
                   max_steps::Integer=1000)
    (parameter === nothing) == (order === nothing) ||
        throw(ArgumentError("supply both parameter and order for a perturbative frame"))
    order === nothing && return exact_generator_frame(A, generator, nothing, nothing, 1,
                                                      relations, max_terms, max_steps)
    return generator_frame(A, generator, parameter, order, nothing, nothing, 1, relations, max_terms, max_steps)
end

"""
    frame_transform(H; generator, parameter=nothing, order=nothing, time=nothing, derivative=nothing,
                    hbar=1, relations=Relations(), max_terms=4096, max_steps=1000)

Transform `H` to the frame `φ = exp(generator) * ψ`. Supplying `parameter`
and `order` selects the expansion through total degree `order` in
`parameter`. With `time` supplied, differentiate the scalar
coefficients of the generator at fixed operators. For a moving operator
or basis, supply `derivative` as the explicit time derivative of the
generator. The exact moving frame requires the generator and its
derivative to commute, giving the connection `im * hbar * derivative`.
Omitting both `time` and `derivative` selects a static frame.
"""
function frame_transform(H::CanonicalExpr; generator::CanonicalExpr, parameter=nothing,
                         order::Union{Nothing,Integer}=nothing,
                         time=nothing, derivative::Union{Nothing,CanonicalExpr}=nothing,
                         hbar=1, relations::Relations=Relations(), max_terms::Integer=4096,
                         max_steps::Integer=1000)
    (parameter === nothing) == (order === nothing) ||
        throw(ArgumentError("supply both parameter and order for a perturbative frame"))
    order === nothing && return exact_generator_frame(H, generator, time, derivative, hbar,
                                                      relations, max_terms, max_steps)
    check_frame_variable(parameter, "parameter", relations)
    hbar isa ScalarValue && belongs(hbar, RealField(), relations) ||
        throw(ArgumentError("hbar must be a real scalar"))
    frame_depends(hbar, parameter) && throw(ArgumentError("hbar must be independent of the parameter"))
    if time !== nothing
        check_frame_variable(time, "time", relations)
        !isequal(time, parameter) && !frame_depends(hbar, time) ||
            throw(ArgumentError("time must be independent of parameter and hbar"))
    end
    return generator_frame(H, generator, parameter, order, time, derivative, hbar, relations,
                           max_terms, max_steps)
end
