function check_sw_endpoint(time)
    finite_real_parameter(time) && !(scalar_raw(time) isa Bool) ||
        throw(ArgumentError("Schrieffer–Wolff evolution endpoints must be finite real scalars"))
end

function sw_dressing(sw, time, unit, relations)
    generator = sw.generator
    if sw.time !== nothing && !isequal(sw.time, time)
        generator = substitute_sum_scalars(generator, Dict(sw.time => time))
    end
    quantum_zero_syntax(generator) && isempty(joint_domain_conditions(generator, relations)) &&
        return unit
    return exp(-generator)
end

"""
    dressing(sw::SchriefferWolffResult, t)

Return the effective-to-lab operator `exp(-S(t))` of the solved SW
frame. A static SW result uses the same dressing at each endpoint.
The perturbation parameter and other scalar inputs remain in the
expression for subsequent compilation.
"""
function dressing(sw::SchriefferWolffResult, time)
    check_sw_endpoint(time)
    unit = bound_expression_identity(sw.generator, sw.relations)
    return sw_dressing(sw, time, unit, sw.relations)
end

function sw_effective_pulse(sw, limits)
    foreach(check_sw_endpoint, limits)
    time = sw.time === nothing ? Symbolics.variable(gensym(:sw_time)) : sw.time
    return propagator(sw.effective_hamiltonian, limits; time, hbar=sw.hbar)
end

function sw_dressed_evolution(sw, pulse, middle, relations)
    (; t0, t1) = propagator_data(pulse)
    unit = propagator_identity(pulse, relations)
    start = sw_dressing(sw, t0, unit, relations)
    finish = isequal(t0, t1) ? start : sw_dressing(sw, t1, unit, relations)
    if is_additive_zero(propagator_interval_width(pulse, relations)) &&
       all(term -> isempty(joint_domain_conditions(term, relations)), (pulse, start, finish))
        return unit
    end
    start_adjoint = start === unit ? unit : adjoint(start)
    factors = filter(!isequal(unit), (finish, middle, start_adjoint))
    return isempty(factors) ? unit : checked_quantum_product(factors...)
end

"""
    propagator(sw::SchriefferWolffResult, (a, b))

Use the stored effective Hamiltonian for the signed interval and restore
both lab-frame endpoint factors. A time-independent effective Hamiltonian
gives a matrix exponential. A time-dependent effective Hamiltonian
retains the held middle propagator.
"""
function propagator(sw::SchriefferWolffResult, limits::Tuple{Any,Any})
    pulse = sw_effective_pulse(sw, limits)
    middle = simplify_propagator(pulse, sw.relations)
    return sw_dressed_evolution(sw, pulse, something(middle, pulse), sw.relations)
end

"""
    magnus(sw::SchriefferWolffResult, (a, b); generator=false, kwargs...)

Use the Magnus expansion for the effective Hamiltonian and restore
the lab-frame endpoint factors. With `generator=true`, return the
effective-frame generator.
"""
function magnus(sw::SchriefferWolffResult, limits::Tuple{Any,Any}; generator::Bool=false,
                relations=sw.relations, kwargs...)
    pulse = sw_effective_pulse(sw, limits)
    middle = magnus(pulse; generator, relations, kwargs...)
    return generator ? middle : sw_dressed_evolution(sw, pulse, middle, relations)
end

"""
    dyson(sw::SchriefferWolffResult, (a, b); kwargs...)

Use the Dyson expansion for the effective Hamiltonian and restore
the lab-frame endpoint factors.
"""
function dyson(sw::SchriefferWolffResult, limits::Tuple{Any,Any}; relations=sw.relations, kwargs...)
    pulse = sw_effective_pulse(sw, limits)
    return sw_dressed_evolution(sw, pulse, dyson(pulse; relations, kwargs...), relations)
end
