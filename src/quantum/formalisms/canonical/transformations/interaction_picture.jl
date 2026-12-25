struct InteractionPicture
    pulse::CanonicalExpr
    finish::CanonicalExpr
    start_adjoint::CanonicalExpr
    relations::Relations
end

function interaction_hamiltonian(H, D, time, origin, hbar, relations, max_terms)
    check_frame_operators(H, D)
    full_quantum_operator_domain(H) && full_quantum_operator_domain(D) ||
        throw(ArgumentError("interaction picture requires full-domain operators"))
    support = quantum_endpoint_data(H).inputs
    all(boundary -> any(isequal(boundary), support), quantum_endpoint_data(D).inputs) ||
        throw(ArgumentError("the interaction-picture reference must act within the Hamiltonian support"))
    check_frame_variable(time, "time", relations)
    max_terms isa Integer && !(max_terms isa Bool) && 0 < max_terms <= typemax(Int) ||
        throw(ArgumentError("max_terms must be a positive machine-sized integer"))
    binding_occurs(time, D) &&
        throw(ArgumentError("the interaction-picture reference must be independent of time"))
    finite_real_parameter(origin) && !frame_depends(origin, time) ||
        throw(ArgumentError("the interaction-picture origin must be a finite, time-independent real scalar"))
    finite_real_parameter(hbar) && !(Symbolics.value(hbar) isa Bool) && !frame_depends(hbar, time) ||
        throw(ArgumentError("hbar must be a finite, time-independent real scalar"))
    inv_hbar = guarded_divide(1, hbar, relations)
    inv_hbar isa ScalarQuotient &&
        throw(ArgumentError("establish that hbar is nonzero before using the interaction picture"))

    scope = harmonic_transition_context(0 * H + 0 * D, relations, Int(max_terms))
    context = _transition_context(scope.template, scope.relations, Int(max_terms), D)
    _transition_zero(context, D - lazy_quantum_adjoint(D), 0) ||
        throw(ArgumentError("the interaction-picture reference must be Hermitian"))
    shifted_time = (time - origin) * inv_hbar
    terms = transition_terms(context, H - D, 0)
    rotated = map(terms) do (weight, word)
        frame_depends(word.factors, time) &&
            throw(ArgumentError("interaction picture requires fixed operator words"))
        gap = transition_gap(context, 0, word, 0; location="in the interaction picture")
        finite_real_parameter(gap) ||
            throw(ArgumentError("interaction picture requires a finite real transition gap, got $gap"))
        iszero(gap) && return weight, word
        phase = gap * shifted_time
        return weight * (cos(phase) + im * sin(phase)), word
    end
    return transition_assemble(context, rotated), inv_hbar
end

"""
    interaction_picture(H, D; time, origin=0, hbar=1, relations=Relations(), max_terms=4096)
    interaction_picture(U, D; origin, relations=Relations(), max_terms=4096)

Use the static Hermitian reference `D` and the frame convention
`W(t) = exp(-im * D * (t - origin) / hbar)`. For a Hamiltonian `H`, return
`W(t)' * (H - D) * W(t)` in transition form. Each fixed operator word
must have an established real commutator gap with `D`. Its scalar envelope
can have arbitrary time dependence.

For a held propagator `U`, use its bound time and `hbar`, and default the
origin to its initial endpoint. The returned object's `pulse` field is the
interaction-picture propagator. Apply [`magnus`](@ref) or [`dyson`](@ref)
to the object to restore both lab-frame endpoint factors automatically.
"""
function interaction_picture(H::CanonicalExpr, D::CanonicalExpr; time=nothing, origin=nothing,
                             hbar=nothing, relations::Relations=Relations(), max_terms=4096)
    if H.method !== propagator
        time === nothing && throw(ArgumentError("supply time for an interaction-picture Hamiltonian"))
        rotated, _ = interaction_hamiltonian(
            H, D, time, something(origin, 0), something(hbar, 1), relations, max_terms,
        )
        return rotated
    end

    time === nothing && hbar === nothing ||
        throw(ArgumentError("a held propagator supplies the interaction-picture time and hbar"))
    data = only(H.arguments)
    data.source_index !== nothing && binding_occurs(data.source_index, D) &&
        throw(ArgumentError("the interaction-picture reference must be independent of time"))
    t0, t1, pulse_hbar = data.domain
    start, finish = data.reversed ? (t1, t0) : (t0, t1)
    origin = something(origin, start)
    rotated, inv_hbar = interaction_hamiltonian(
        data.body, D, data.index, origin, pulse_hbar, relations, max_terms,
    )
    pulse = bound_expression(propagator,
        BoundExpression(rotated, data.index, data.name, data.domain, data.reversed, data.source_index), H.algebra)
    W_finish = exp((-im * ((finish - origin) * inv_hbar)) * D)
    W_start_adjoint = exp((im * ((start - origin) * inv_hbar)) * D)
    return InteractionPicture(pulse, W_finish, W_start_adjoint, relations)
end

"""
    magnus(picture; generator=false, kwargs...)

Return the Magnus approximation in the lab frame, including the two exact
endpoint factors. With `generator=true`, return the interaction-frame
generator.
"""
function magnus(picture::InteractionPicture; generator::Bool=false, relations=picture.relations, kwargs...)
    result = magnus(picture.pulse; generator, relations, kwargs...)
    return generator ? result : picture.finish * result * picture.start_adjoint
end

"""
    dyson(picture; kwargs...)

Return the truncated Dyson series in the lab frame, including the two
exact endpoint factors.
"""
function dyson(picture::InteractionPicture; relations=picture.relations, kwargs...)
    return picture.finish * dyson(picture.pulse; relations, kwargs...) * picture.start_adjoint
end
