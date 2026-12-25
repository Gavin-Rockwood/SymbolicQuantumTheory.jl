"""
    commutator_free(U; order=4, relations=Relations())

Approximate a held propagator over one signed interval. Use exponential
midpoint at order two, or the two-exponential Alvermann–Fehske formula
with two Gauss samples at order four. Here `order` denotes convergence
in the step size. The exponential acting first is the rightmost factor.
A time-independent Hamiltonian gives its exact exponential. Symbolic
endpoints remain symbolic until substitution or compilation.
"""
function commutator_free(pulse::CanonicalExpr; order=4, relations=Relations())
    pulse.method === propagator ||
        throw(ArgumentError("commutator-free propagation requires one held propagator"))
    order isa Integer && order in (2, 4) ||
        throw(ArgumentError("commutator-free order must be 2 or 4"))
    data = time_series_data(pulse, relations)
    data.generator === nothing && return propagator_identity(pulse, relations)
    data.constant && return exp(data.generator)
    data.width === nothing && throw(ArgumentError("the propagator interval width must be finite"))

    width = basis_literal(data.width)
    half_width = contraction_arithmetic(*, data.width, 1 // 2)
    midpoint = contraction_arithmetic(+, data.t0, half_width)
    midpoint === nothing && throw(ArgumentError("the propagator midpoint must be finite"))
    midpoint = basis_literal(midpoint)
    if order == 2
        return exp(width * time_series_sample(data, midpoint))
    end

    displacement = (1 // 6) * exact_scalar_call(sqrt, 3)
    shift = width * displacement
    first = time_series_sample(data, midpoint - shift)
    second = time_series_sample(data, midpoint + shift)
    α, β = 1 // 4 - displacement, 1 // 4 + displacement
    later = exp(width * (α * first + β * second))
    earlier = exp(width * (β * first + α * second))
    return later * earlier
end
