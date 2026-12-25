struct VanVleckKick{P,R,M}
    period::P
    inverse_period::R
    modes::M
    zero::CanonicalExpr
end

struct VanVleckMicromotion{K}
    kick::K
    identity::CanonicalExpr
end

struct VanVleckResult{K,M,P,B}
    hamiltonian::CanonicalExpr
    kick::K
    micromotion::M
    period::P
    hbar::B
    order::Int
    rate::CanonicalExpr
end

function (kick::VanVleckKick)(time)
    floquet_real(time, "kick time")
    isempty(kick.modes) && return kick.zero
    elapsed = floquet_phase(time, 0, kick.period)
    fraction = elapsed * kick.inverse_period
    terms = map(kick.modes) do (mode, operator)
        phase = floquet_phase(mode, fraction)
        return isone(phase) ? operator : phase * operator
    end
    result = ordered_sum(terms, kick.zero.algebra)
    return same_joint_endpoints(result, kick.zero) ? result : result + kick.zero
end

function (motion::VanVleckMicromotion)(time)
    kick = motion.kick(time)
    return quantum_zero_syntax(kick) ? motion.identity : exp((-im) * kick)
end

"""
    van_vleck(H; time, period, order=2, hbar=1, relations=Relations(), max_terms=4096)

Construct the zero-mean-kick van Vleck approximation of a periodic
Hermitian Hamiltonian. The frequencies must be established integer
multiples of `2π / period`, with a positive period and nonzero `hbar`.
The expansion `order` counts inverse powers of the fundamental frequency
and may be zero, one, or two.

The result exposes the effective `hamiltonian`, the dimensionless Hermitian
`kick(t)` through inverse-frequency degree `order + 1`, and
`micromotion(t) = exp(-im * kick(t))`. The written drive sets the phase
of the kick. The result also records `period`, `hbar`, and `order`.
Use [`propagator`](@ref) with a pair of endpoints to reconstruct the
lab-frame gate with both micromotion factors.
"""
function van_vleck(H::CanonicalExpr; time, period, order=2, hbar=1,
                   relations=Relations(), max_terms=4096)
    order, remaining = time_series_limits(order, max_terms)
    order <= 2 || throw(ArgumentError("van Vleck order must be an integer between 0 and 2"))
    identity = validate_periodic_hamiltonian(H, time, period, hbar, relations)
    modes = floquet_modes(H, time, period, relations, remaining[])
    zero = selected_zero(H)
    (; hamiltonian, kick_modes) = van_vleck_series(modes, H, period, hbar, order, relations, remaining[])
    ordered_modes = Tuple(sort!(collect(kick_modes); by=first))
    kick = VanVleckKick(period, basis_literal(floquet_reciprocal(period, relations)), ordered_modes, zero)
    motion = VanVleckMicromotion(kick, identity)
    rate = periodic_hamiltonian_rate(hamiltonian, time, hbar, relations)
    return VanVleckResult(hamiltonian, kick, motion, period, hbar, order, rate)
end

"""
    propagator(V::VanVleckResult, (a, b))

Reconstruct the signed-interval gate using the van Vleck effective
Hamiltonian and the micromotion at both endpoints.
"""
function propagator(V::VanVleckResult, limits::Tuple{Any,Any})
    motion = V.micromotion
    return periodic_propagator(motion, V.rate, motion.identity, isempty(V.kick.modes), limits)
end
