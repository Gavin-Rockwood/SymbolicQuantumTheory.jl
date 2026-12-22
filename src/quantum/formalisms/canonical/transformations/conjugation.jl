mutable struct ClosureWork
    remaining::Int
    unknown::Bool
    known::Bool
    unknown_only::Bool
end

ClosureWork(remaining) = ClosureWork(remaining, false, false, false)

transition_expansion_limit(::ClosureWork, degree) = throw(ClosureStop(:max_terms))
transition_bracket_limit(::ClosureWork, degree) = throw(ClosureStop(:max_terms))

function charge_transition_work!(work::ClosureWork, count)
    count <= work.remaining || throw(ClosureStop(:max_terms))
    work.remaining -= count
    return nothing
end

function transition_reduce_scalar(work::ClosureWork, value, relations)
    function reduce(coefficient)
        limit = min(EXACT_SCALAR_EXPANSION_LIMIT, work.remaining)
        size = if coefficient isa Complex
            max(scalar_expansion_size(real(coefficient), limit),
                scalar_expansion_size(imag(coefficient), limit))
        else
            scalar_expansion_size(coefficient, limit)
        end
        size <= limit || throw(ClosureStop(:max_terms))
        return reduce_exact_scalar(coefficient, relations)
    end
    return transition_scalar(value, relations; reduce, fractions=false)
end

function transition_validate_context(work::ClosureWork, A, relations)
    if A.method in ((+), (-), (*))
        foreach(factor -> transition_validate_context(work, factor, relations), A.arguments)
    elseif transition_standard_atom(A, relations)
        atom = A.method === adjoint ? only(A.arguments) : A
        value = only(atom.arguments)
        if value isa Number
            supported_scalar_tree(value, relations) || throw(ClosureStop(:unresolved_domain))
        end
    elseif A.method === identity && only(A.arguments) isa Union{CanonicalLeaf,ScalarQuotient}
        throw(ClosureStop(:unresolved_domain))
    else
        throw(ClosureStop(:unsupported_form))
    end
    return nothing
end

function transition_primitive_bracket(work::ClosureWork, ctx, A, B, degree)
    # Keep both words until the full bracket is collected, since unknown
    # primitive brackets can cancel across terms. A surviving free bracket
    # stops the search before it generates arbitrarily long words.
    forward, reverse = A * B, B * A
    a, b = transition_product_rule(ctx, forward), transition_product_rule(ctx, reverse)
    if a === nothing && b === nothing
        work.unknown = true
    else
        work.known = true
        work.unknown_only && return nothing
    end
    return something(a, forward) - something(b, reverse)
end

function transition_known_brackets(work::ClosureWork, corrections)
    corrections === nothing || (work.known = true)
    return !work.unknown_only
end

function canonical_closure_context(S::CanonicalExpr, A::CanonicalExpr, relations, max_terms;
                                   work=ClosureWork(max_terms))
    check_frame_operators(S, A)
    template = S + A
    return _transition_context(template, relations, max_terms; work)
end

closure_terms(ctx::TransitionContext{ClosureWork}, A) = transition_terms(ctx, A, 0)
closure_operator(ctx::TransitionContext{ClosureWork}, word) =
    isempty(word.factors) ? transition_assemble(ctx, [(1, word)]) :
    _transition_scope(ctx, weighted_quantum_word(1, word.factors))
transition_bracket_reuse(::ClosureWork) = false

function closure_bracket(ctx::TransitionContext{ClosureWork}, S, A)
    ctx.work.unknown = false
    ctx.work.known = false
    bracket = _transition_bracket(ctx, S, A, 0)
    if ctx.work.unknown && !closure_zero(ctx, bracket)
        ctx.work.known || throw(ClosureStop(:unsupported_form))
        ctx.work.unknown_only = true
        unknown = try
            _transition_bracket(ctx, S, A, 0)
        finally
            ctx.work.unknown_only = false
        end
        closure_zero(ctx, unknown) || throw(ClosureStop(:unsupported_form))
    end
    return bracket
end
closure_zero(ctx::TransitionContext{ClosureWork}, A) = _transition_zero(ctx, A, 0)
closure_equivalent(ctx::TransitionContext{ClosureWork}, A, B) = closure_zero(ctx, A - B)
closure_add(ctx::TransitionContext{ClosureWork}, a, b) = transition_scalar(ctx, a + b)
closure_scalar(ctx::TransitionContext{ClosureWork}, value) = transition_scalar(ctx, value)
closure_scalar_relations(ctx::TransitionContext{ClosureWork}) = ctx.relations
function closure_chain_exact(ctx::TransitionContext{ClosureWork}, expr)
    if expr.method === identity
        value = only(expr.arguments)
        return !(value isa Number) || closure_proof_exact(value)
    end
    return all(term -> closure_chain_exact(ctx, term), expr.arguments)
end
closure_scalar_function(ctx::TransitionContext{ClosureWork}, f, value) =
    transition_scalar(ctx, exact_scalar_call(f, value))
closure_action_charge!(ctx::TransitionContext{ClosureWork}, count) =
    charge_transition_work!(ctx.work, count)

function closure_reconstruct(ctx::TransitionContext{ClosureWork}, operators, coordinates)
    length(operators) == length(coordinates) || throw(DimensionMismatch("closure coordinates must match the operators"))
    words = Tuple{Number,OrderedQuantumWord}[]
    for (operator, coefficient) in zip(operators, coordinates)
        iszero(coefficient) && continue
        for (weight, word) in closure_terms(ctx, operator)
            push!(words, (transition_scalar(ctx, weight * coefficient), word))
        end
    end
    return transition_assemble(ctx, words)
end

function closure_scalar_ratio(ctx, numerator, denominator)
    if denominator isa Union{Integer,Rational}
        return numerator * inv(denominator // 1)
    elseif isone(denominator)
        return numerator
    elseif isequal(denominator, -1)
        return -numerator
    end
    value = guarded_divide(numerator, denominator, ctx.relations)
    return value isa Number ? transition_scalar(ctx, value) : nothing
end

function closure_eigenvalue(ctx::TransitionContext{ClosureWork}, S, A)
    image = closure_bracket(ctx, S, A)
    terms = closure_terms(ctx, image)
    isempty(terms) && return 0
    source = closure_terms(ctx, A)
    length(source) == length(terms) || return nothing
    weights = Dict(last(term) => first(term) for term in terms)
    rate = nothing
    for (weight, word) in source
        coefficient = get(weights, word, nothing)
        coefficient === nothing && return nothing
        rate = closure_scalar_ratio(ctx, coefficient, weight)
        rate === nothing || break
    end
    if rate === nothing && length(source) == 1
        # The scalar can cancel without dividing by it. Compute the rate
        # of the unweighted word and verify the complete weighted equation.
        word = last(only(source))
        basis = closure_operator(ctx, word)
        rate = transition_single_word_rate(closure_terms(ctx, closure_bracket(ctx, S, basis)), word)
    end
    return rate !== nothing && closure_equivalent(ctx, image, rate * A) ? rate : nothing
end

function commutator_closure(S::CanonicalExpr, A::CanonicalExpr;
                            relations::Relations=Relations(), max_steps::Integer=1000,
                            max_terms::Integer=4096)
    check_closure_limits(max_steps, max_terms)
    ctx = canonical_closure_context(S, A, relations, max_terms)
    try
        closure_terms(ctx, S)
    catch error
        error isa ClosureStop || rethrow()
        return closure_inconclusive((), error.reason)
    end
    return closure_search(ctx, S, A; max_steps, max_terms)
end

function closure_fallback(ctx::TransitionContext{ClosureWork}, S, A, step!)
    length(closure_terms(ctx, A)) > 1 || return nothing
    step!()
    return closure_eigenvalue(ctx, S, A)
end
