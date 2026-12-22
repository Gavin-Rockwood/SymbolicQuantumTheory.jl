"""
    rotating_frame(H, F; time, hbar=1, relations=Relations(), max_terms=4096)

Apply the exact frame `U = exp(im * time * F)` on a finite operator
harmonic expansion. `F` is a time-independent self-adjoint angular
frequency operator. Each operator word must have an established gap
under its commutator with `F`. A term `exp(-im * ν * time) * T` with
`[F, T] = q*T` acquires frequency `ν-q`. The connection contributes
`-hbar * F` to the static harmonic.
"""
function rotating_frame(H::CanonicalExpr, F::CanonicalExpr; time, hbar=1,
                        relations::Relations=Relations(), max_terms::Integer=4096)
    check_frame_operators(H, F)
    check_frame_variable(time, "time", relations)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    hbar isa Number && belongs(hbar, RealField(), relations) && !frame_depends(hbar, time) ||
        throw(ArgumentError("hbar must be a time-independent real scalar"))
    frame_depends(F, time) && throw(ArgumentError("the rotating-frame operator must be independent of time"))
    template = 0 * H + 0 * F
    scope = harmonic_transition_context(template, relations, max_terms)
    context = _transition_context(scope.template, scope.relations, max_terms, F)
    _transition_zero(context, F - lazy_quantum_adjoint(F), 0) ||
        throw(ArgumentError("the rotating-frame operator must be self-adjoint"))
    terms = Dict{Number,CanonicalExpr}()
    function insert(frequency, value)
        frequency = transition_scalar(context, frequency)
        terms[frequency] = add_frame_coefficient(get(terms, frequency, nothing), value)
    end
    remaining = Ref(max_terms)
    for (frequency, coefficient) in frame_harmonics(H, time; relations, max_terms)
        for (weight, word) in transition_terms(context, coefficient, 0)
            charge_harmonic_terms!(remaining)
            shift = transition_gap(context, 0, word, 0)
            insert(frequency - shift, transition_assemble(context, [(weight, word)]))
        end
    end
    insert(0, -hbar * F)
    for frequency in collect(keys(terms))
        words = transition_terms(context, terms[frequency], 0)
        if isempty(words)
            delete!(terms, frequency)
        else
            terms[frequency] = transition_assemble(context, words)
        end
    end
    return reconstruct_harmonics(terms, time, template; relations)
end

"""
    rwa(H; time, cutoff=0, fast_frequencies=(), report=false, relations=Relations(), max_terms=4096)

Apply a rotating-wave approximation by retaining harmonics with
`abs(frequency) <= cutoff`. The cutoff is in angular-frequency units.
For zero cutoff, a `Nonzero` fact establishes that a symbolic frequency
is fast. List additional known fast frequencies in `fast_frequencies`.
Each listing applies to both signs. An unresolved comparison throws.
With `report=true`, return `(; kept, dropped)`.
"""
function rwa(H::CanonicalExpr; time, cutoff::Real=0, fast_frequencies=(), report::Bool=false,
             relations::Relations=Relations(), max_terms::Integer=4096)
    is_concrete_scalar(cutoff) && isfinite(cutoff) && cutoff >= 0 ||
        throw(ArgumentError("the RWA cutoff must be a finite nonnegative real number"))
    for frequency in fast_frequencies
        frequency isa Real && !frame_depends(frequency, time) &&
            !iszero(transition_scalar(frequency, relations)) ||
            throw(ArgumentError("fast frequencies must be time-independent nonzero real frequencies"))
    end
    kept = Dict{Number,CanonicalExpr}()
    dropped = Dict{Number,CanonicalExpr}()
    for (frequency, operator) in frame_harmonics(H, time; relations, max_terms)
        fast = if is_concrete_scalar(frequency)
            abs(frequency) > cutoff
        elseif any(f -> iszero(transition_scalar(frequency - f, relations)) ||
                         iszero(transition_scalar(frequency + f, relations)), fast_frequencies)
            true
        elseif iszero(cutoff) && harmonic_nonzero(frequency, relations)
            true
        else
            throw(ArgumentError("unresolved RWA cutoff comparison for frequency $frequency"))
        end
        (fast ? dropped : kept)[frequency] = operator
    end
    result = reconstruct_harmonics(kept, time, H; relations)
    report || return result
    return (; kept=result, dropped=reconstruct_harmonics(dropped, time, H; relations))
end
