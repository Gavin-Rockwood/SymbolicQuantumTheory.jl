# Internally a coefficient is a sum of operator amplitudes multiplying exp(-im*ν*time).
struct SWHarmonics
    amplitudes::Dict{Number,CanonicalExpr}
end

function sw_add_harmonic!(amplitudes, frequency, value)
    current = get(amplitudes, frequency, nothing)
    amplitudes[frequency] = current === nothing ? value : current + value
    return amplitudes
end

function Base.:+(A::SWHarmonics, B::SWHarmonics)
    result = copy(A.amplitudes)
    for (frequency, value) in B.amplitudes
        sw_add_harmonic!(result, frequency, value)
    end
    return SWHarmonics(result)
end

Base.:*(scalar::Number, A::SWHarmonics) =
    SWHarmonics(Dict{Number,CanonicalExpr}(frequency => scalar * value
                                         for (frequency, value) in A.amplitudes))

Base.:-(A::SWHarmonics) = -1 * A
Base.:-(A::SWHarmonics, B::SWHarmonics) = A + (-B)
Base.adjoint(A::SWHarmonics) =
    SWHarmonics(Dict{Number,CanonicalExpr}(-frequency => lazy_quantum_adjoint(value)
                                         for (frequency, value) in A.amplitudes))

function frame_term_count(A::SWHarmonics, limit)
    terms = 0
    for value in values(A.amplitudes)
        terms += frame_term_count(value, limit - terms)
    end
    return max(terms, 1)
end

sw_harmonic_derivative(A::SWHarmonics) =
    SWHarmonics(Dict{Number,CanonicalExpr}(frequency => (-im * frequency) * value
                                         for (frequency, value) in A.amplitudes
                                         if !iszero(frequency)))

function sw_check_driven_inputs(H0, conserve, parameter, time, hbar, relations)
    check_frame_variable(time, "time", relations)
    hbar isa Number && belongs(hbar, RealField(), relations) &&
        (!is_concrete_scalar(hbar) || isfinite(hbar)) ||
        throw(ArgumentError("hbar must be a finite real scalar"))
    !isequal(time, parameter) && !frame_depends((H0, conserve, hbar), time) ||
        throw(ArgumentError("time must be independent of parameter, H0, conserved charges and hbar"))
    sw_check_expression_parameter(parameter, hbar)
    return nothing
end

function sw_normalize_harmonics(ctx, A, degree)
    collected = Dict{Number,CanonicalExpr}()
    for (frequency, value) in A.amplitudes
        sw_add_harmonic!(collected, transition_scalar(ctx, frequency), value)
    end
    result = Dict{Number,CanonicalExpr}()
    remaining = Ref(ctx.budget)
    for (frequency, value) in collected
        terms = transition_terms(ctx, value, degree)
        charge_transition_terms!(remaining, length(terms), degree)
        isempty(terms) || (result[frequency] = transition_assemble(ctx, terms))
    end
    return SWHarmonics(result)
end

function sw_harmonic_bracket(ctx, A, B, degree)
    result = Dict{Number,CanonicalExpr}()
    remaining = Ref(ctx.budget)
    for (ν, a) in A.amplitudes, (μ, b) in B.amplitudes
        charge_transition_terms!(remaining, 1, degree)
        bracket = _transition_bracket(ctx, a, b, degree)
        _transition_zero(ctx, bracket, degree) && continue
        count = transition_term_count(bracket, remaining[], degree)
        charge_transition_terms!(remaining, count, degree)
        sw_add_harmonic!(result, transition_scalar(ctx, ν + μ), bracket)
    end
    return sw_normalize_harmonics(ctx, SWHarmonics(result), degree)
end

function sw_harmonic_gap(ctx, word, frequency, hbar, degree)
    gap = transition_gap(ctx, 0, word, degree)
    return transition_scalar(ctx, gap - hbar * frequency)
end

function sw_split_harmonics(ctx, A, hbar, degree)
    kept = Dict{Number,CanonicalExpr}()
    eliminated = Dict{Number,CanonicalExpr}()
    for (frequency, value) in A.amplitudes
        kept_terms, eliminated_terms = [], []
        for term in transition_terms(ctx, value, degree)
            word = last(term)
            retained = isempty(ctx.charges) ?
                       iszero(sw_harmonic_gap(ctx, word, frequency, hbar, degree)) :
                       transition_retained(ctx, word, degree)
            push!(retained ? kept_terms : eliminated_terms, term)
        end
        isempty(kept_terms) || (kept[frequency] = transition_assemble(ctx, kept_terms))
        isempty(eliminated_terms) || (eliminated[frequency] = transition_assemble(ctx, eliminated_terms))
    end
    return SWHarmonics(kept), SWHarmonics(eliminated)
end

function sw_solve_harmonics(ctx, A, hbar, degree)
    result = Dict{Number,CanonicalExpr}()
    for (frequency, value) in A.amplitudes
        terms = map(transition_terms(ctx, value, degree)) do (weight, word)
            gap = sw_harmonic_gap(ctx, word, frequency, hbar, degree)
            T = weighted_quantum_word(1, word.factors)
            iszero(gap) &&
                throw(ArgumentError("resonant eliminated transition $T at harmonic $frequency and SW degree $degree"))
            is_concrete_scalar(gap) && !isfinite(gap) &&
                throw(ArgumentError("nonfinite harmonic gap for transition $T at SW degree $degree"))
            quotient = guarded_divide(weight, gap, ctx.relations)
            if quotient isa ScalarQuotient &&
               condition_status(Assumption(-gap, Nonzero()), ctx.relations) === Established
                quotient = guarded_divide(-weight, -gap, ctx.relations)
            end
            quotient isa ScalarQuotient &&
                throw(ArgumentError("unresolved harmonic gap $gap for transition $T at frequency $frequency and SW degree $degree; supply a Nonzero assumption"))
            coefficient = gap isa Union{Integer,Rational} ? weight * inv(gap // 1) : quotient
            return coefficient, word
        end
        result[frequency] = transition_assemble(ctx, terms)
    end
    return SWHarmonics(result)
end

function sw_driven_frame(ctx, time, max_terms)
    relations = ctx.relations
    return (; normalize=(A, n) -> sw_normalize_harmonics(ctx, A, n),
            bracket=(A, B, n) -> sw_harmonic_bracket(ctx, A, B, n),
            equal=(A, B, n, scale=nothing) -> isempty(sw_normalize_harmonics(ctx, A-B, n).amplitudes),
            max_terms,
            input=A -> SWHarmonics(frame_harmonics(A, time; relations, max_terms)),
            output=A -> reconstruct_harmonics(A.amplitudes, time, ctx.template; relations))
end

function sw_driven_backend(H0, V, conserve, time, hbar, relations, max_terms)
    ctx = _algebraic_sw_backend(H0, 0 * V, relations, conserve, max_terms)
    return merge(sw_driven_frame(ctx, time, max_terms),
                 (; split=(A, n) -> sw_split_harmonics(ctx, A, hbar, n),
                    solve=(A, n) -> sw_solve_harmonics(ctx, A, hbar, n), adjoint=adjoint))
end
