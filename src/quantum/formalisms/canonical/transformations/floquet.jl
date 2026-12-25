struct FloquetMicromotion{P,R}
    period::P
    origin::R
    identity::CanonicalExpr
    rate::CanonicalExpr
    partial::CanonicalExpr
    elapsed::Symbolics.Num
    constant::Bool
end

struct FloquetMagnusResult{M,P,R,B}
    hamiltonian::CanonicalExpr
    micromotion::M
    period::P
    origin::R
    order::Int
    hbar::B
end

function floquet_real(value, name)
    finite_real_parameter(value) && !(scalar_raw(value) isa Bool) ||
        throw(ArgumentError("$name must be a finite real scalar"))
    return value
end

# The caller has already established that the period or hbar is nonzero.
function floquet_reciprocal(value, relations)
    inverse = frame_reciprocal(value, relations)
    return inverse isa Number ? inverse : 1 / value
end

function floquet_integer(value)
    raw = scalar_raw(value)
    raw isa Real && isfinite(raw) && typemin(Int) < raw < typemax(Int) && isinteger(raw) ||
        return nothing
    return Int(raw)
end

function floquet_harmonic_index(frequency, period, relations)
    is_additive_zero(frequency) && return 0
    f, p = scalar_raw.((frequency, period))
    if f isa Real && p isa Real && (f isa AbstractFloat || p isa AbstractFloat)
        product = f * p
        turn = 2 * oftype(product, π)
        ratio = product / turn
        if isfinite(ratio) && typemin(Int) < ratio < typemax(Int)
            k = round(Int, ratio)
            # The rounded value is only a candidate. Require an exact match
            # to either the tone or a period constructed from that tone.
            if !iszero(k) && (f == k * (turn / p) || f == (k * turn) / p || p == (k * turn) / f)
                return k
            end
        end
    else
        phase = transition_scalar(Symbolics.Num(frequency) * period, relations)
        turns = transition_scalar(phase / (2 * Symbolics.Num(π)), relations)
        k = floquet_integer(turns)
        k !== nothing && !iszero(k) && return k
        if !(f isa Real && p isa Real)
            # The ordinary Julia expression 2π / ω contains a floating turn
            # even when ω is symbolic. Cancel that same literal algebraically.
            turns = transition_scalar(phase / (2π), relations)
            k = floquet_integer(turns)
            k !== nothing && !iszero(k) && return k
        end
    end
    throw(ArgumentError("frequency $frequency is not an established integer harmonic of period $period"))
end

function floquet_modes(H, time, period, relations, max_terms)
    modes = Dict{Int,CanonicalExpr}()
    for (frequency, operator) in frame_harmonics(H, time; relations, max_terms)
        harmonic = floquet_harmonic_index(frequency, period, relations)
        haskey(modes, harmonic) && throw(ArgumentError("distinct frequencies correspond to Floquet harmonic $harmonic"))
        modes[harmonic] = operator
    end
    return modes
end

function floquet_phase(time, origin, period)
    offset = contraction_arithmetic(-, time, origin)
    offset === nothing && throw(ArgumentError("Floquet time offset must be finite"))
    (is_additive_zero(offset) || isequal(offset, period) || isequal(offset, -period)) && return 0
    d, p = scalar_raw.((offset, period))
    if d isa Real && p isa Real
        ratio = d / p
        if isfinite(ratio) && typemin(Int) < ratio < typemax(Int)
            cycle = round(Int, ratio)
            isequal(time, origin + cycle * period) && return 0
        end
    end
    return mod(offset, period)
end

floquet_exponential(generator, identity) =
    quantum_zero_syntax(generator) ? identity : exp(generator)

function validate_periodic_hamiltonian(H, time, period, hbar, relations)
    check_frame_variable(time, "time", relations)
    floquet_real(period, "Floquet period")
    exact_scalar_positive(period, relations) ||
        throw(ArgumentError("Floquet period must be positive"))
    any(value -> frame_depends(value, time), (period, hbar)) &&
        throw(ArgumentError("Floquet period and hbar must be independent of time"))
    checked = propagator(H, (0, 0); time, hbar)
    isempty(joint_domain_conditions(checked, relations)) ||
        throw(ArgumentError("establish the Hamiltonian domain conditions and nonzero hbar before expanding periodic evolution"))
    (quantum_zero_syntax(H) || propagator_hermitian(H, relations)) ||
        throw(ArgumentError("periodic evolution requires a Hermitian Hamiltonian"))
    return propagator_identity(checked, relations)
end

function periodic_hamiltonian_rate(hamiltonian, time, hbar, relations)
    quantum_zero_syntax(hamiltonian) && return hamiltonian
    static = propagator(hamiltonian, (0, 0); time, hbar)
    return propagator_generator(static, relations)
end

function (motion::FloquetMicromotion)(time)
    floquet_real(time, "micromotion time")
    motion.constant && return motion.identity
    elapsed = floquet_phase(time, motion.origin, motion.period)
    is_additive_zero(elapsed) && return motion.identity
    partial = substitute_sum_scalars(motion.partial, Dict(motion.elapsed => elapsed))
    U = floquet_exponential(partial, motion.identity)
    quantum_zero_syntax(motion.rate) && return U
    correction = floquet_exponential((-elapsed) * motion.rate, motion.identity)
    return U === motion.identity ? correction : U * correction
end

"""
    floquet_magnus(H; time, period, origin=0, order=2, hbar=1,
                  relations=Relations(), max_terms=4096)

Construct a stroboscopic Floquet approximation from the Magnus expansion
through `order` in the Hamiltonian, from one through four. Supply a
Hermitian Hamiltonian with fixed operator coefficients and frequencies
that are established integer multiples of `2π / period`. The period
must be positive and `hbar` must be nonzero.

The result exposes `hamiltonian`, the constant Floquet Hamiltonian,
and `micromotion(t)`, the periodic operator equal to the identity at
the specified `origin`. It retains `period`, `origin`, `order` and
`hbar`. Evaluate [`propagator`](@ref) on the result and a pair of
endpoints to obtain the lab-frame gate with both micromotion factors.
With symbolic endpoints, the remainder modulo `period` remains explicit.
"""
function floquet_magnus(H::CanonicalExpr; time, period, origin=0, order=2, hbar=1,
                       relations=Relations(), max_terms=4096)
    order, remaining = time_series_limits(order, max_terms)
    1 <= order <= 4 || throw(ArgumentError("Floquet–Magnus order must be an integer between 1 and 4"))
    floquet_real(origin, "Floquet origin")
    identity = validate_periodic_hamiltonian(H, time, period, hbar, relations)
    frame_depends(origin, time) && throw(ArgumentError("Floquet origin must be independent of time"))

    modes = floquet_modes(H, time, period, relations, remaining[])
    if all(iszero, keys(modes))
        hamiltonian = get(() -> selected_zero(H), modes, 0)
        rate = periodic_hamiltonian_rate(hamiltonian, time, hbar, relations)
        motion = FloquetMicromotion(period, origin, identity, rate, rate, time, true)
        return FloquetMagnusResult(hamiltonian, motion, period, origin, order, hbar)
    end

    (; cycle, partial, elapsed) = floquet_generators(modes, H, period, origin, hbar, order, relations, remaining[])
    rate, hamiltonian = if quantum_zero_syntax(cycle)
        zero = selected_zero(H)
        zero, zero
    else
        rate = basis_literal(floquet_reciprocal(period, relations)) * cycle
        rate, (im * hbar) * rate
    end
    motion = FloquetMicromotion(period, origin, identity, rate, partial, elapsed, false)
    return FloquetMagnusResult(hamiltonian, motion, period, origin, order, hbar)
end

"""
    propagator(F::FloquetMagnusResult, (a, b))

Reconstruct a gate on the signed interval from the Floquet evolution
and the micromotion at each endpoint.
"""
function propagator(F::FloquetMagnusResult, limits::Tuple{Any,Any})
    motion = F.micromotion
    return periodic_propagator(motion, motion.rate, motion.identity, motion.constant, limits)
end

function periodic_propagator(motion, rate, identity, constant, limits)
    a, b = limits
    floquet_real(a, "Floquet lower endpoint")
    floquet_real(b, "Floquet upper endpoint")
    duration = contraction_arithmetic(-, b, a)
    duration === nothing && throw(ArgumentError("Floquet interval width must be finite"))
    is_additive_zero(duration) && return identity
    average = floquet_exponential(duration * rate, identity)
    constant && return average
    left, right = motion(b), motion(a)
    result = if left === identity
        average
    elseif average === identity
        left
    else
        left * average
    end
    right === identity && return result
    return result === identity ? adjoint(right) : result * adjoint(right)
end
