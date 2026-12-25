function charge_harmonic_terms!(remaining, count=1)
    remaining[] >= count || throw(ArgumentError("the harmonic expansion exceeds max_terms"))
    remaining[] -= count
    return nothing
end

function add_scalar_harmonic!(out, frequency, amplitude, relations)
    key = transition_scalar(frequency, relations)
    weight = transition_scalar(get(out, key, 0) + amplitude, relations)
    if iszero(weight)
        delete!(out, key)
    else
        out[key] = weight
    end
    return out
end

function convolve_scalar_harmonics(left, right, relations, remaining)
    out = Dict{Number,Number}()
    for (a, x) in left, (b, y) in right
        charge_harmonic_terms!(remaining)
        add_scalar_harmonic!(out, a + b, x * y, relations)
    end
    return out
end

harmonic_phase_factor(value) = iszero(value) ? 1 : exp(value)
function harmonic_phase_factor(value::Complex)
    angle = imag(value)
    radial = harmonic_phase_factor(real(value))
    return iszero(angle) ? radial : radial * (cos(angle) + im * sin(angle))
end

function harmonic_components(head, argument, time, relations; phase_factor=harmonic_phase_factor)
    slope = frame_scalar_derivative(argument, time)
    phase = transition_scalar(argument - slope * time, Relations())
    !frame_depends(slope, time) && !frame_depends(phase, time) || return nothing
    slope = transition_scalar(slope, relations)
    phase = transition_scalar(phase, relations)
    !frame_depends(slope, time) && !frame_depends(phase, time) || return nothing
    if head === exp
        iszero(real(slope)) || return nothing
        return ((-imag(slope), phase_factor(phase)),)
    end
    iszero(imag(slope)) || return nothing
    weight = head === cos ? 1 // 2 : im * (1 // 2)
    coefficient = weight * phase_factor(-im * phase)
    partner = iszero(imag(phase)) ? conj(coefficient) : conj(weight) * phase_factor(im * phase)
    return ((real(slope), coefficient), (-real(slope), partner))
end

function harmonic_phase(head, argument, time, relations)
    components = harmonic_components(head, argument, time, relations)
    components === nothing && throw(ArgumentError("a harmonic phase must be affine in time with a real frequency"))
    out = Dict{Number,Number}()
    for (frequency, weight) in components
        add_scalar_harmonic!(out, frequency, weight, relations)
    end
    return out
end

harmonic_static_weight(value) = value
harmonic_static_weight(value::Complex) =
    complex(harmonic_static_weight(real(value)), harmonic_static_weight(imag(value)))

function harmonic_static_weight(value::Symbolics.Num)
    raw = Symbolics.value(value)
    SymbolicUtils.iscall(raw) || return value
    head = SymbolicUtils.operation(raw)
    args = map(Symbolics.wrap, SymbolicUtils.arguments(raw))
    if head in (exp, cos, sin) && iszero(only(args))
        return head === sin ? 0 : 1
    elseif head in ((+), (-), (*), (/), (^))
        reduced = map(harmonic_static_weight, args)
        if !isequal(args, reduced)
            return head in ((+), (*)) ? foldl(head, reduced) : head(reduced...)
        end
    end
    return value
end

function harmonic_nonzero(value, relations)
    transition_nonzero(value, relations) && return true
    is_concrete_scalar(value) && return !iszero(value)
    raw = Symbolics.value(value)
    SymbolicUtils.iscall(raw) || return false
    args = map(Symbolics.wrap, SymbolicUtils.arguments(raw))
    method = SymbolicUtils.operation(raw)
    if method in ((+), (-)) && length(args) == 1
        return harmonic_nonzero(only(args), relations)
    elseif method in ((*), (/))
        return all(argument -> harmonic_nonzero(argument, relations), args)
    elseif method === (^) && Symbolics.value(last(args)) isa Integer
        return harmonic_nonzero(first(args), relations)
    end
    return false
end

function harmonic_reciprocal(value, relations)
    inverse = frame_reciprocal(value, relations)
    inverse isa Number && return inverse
    harmonic_nonzero(value, relations) && return 1 / value
    throw(ArgumentError("a harmonic amplitude has unresolved division by $value"))
end

function extract_scalar_harmonics(value, time, relations, remaining)
    charge_harmonic_terms!(remaining)
    if !frame_depends(value, time)
        out = Dict{Number,Number}()
        return add_scalar_harmonic!(out, 0, harmonic_static_weight(value), relations)
    end
    recurse(x) = extract_scalar_harmonics(x, time, relations, remaining)
    if value isa Complex
        out = recurse(real(value))
        for (f, c) in recurse(imag(value))
            add_scalar_harmonic!(out, f, im * c, relations)
        end
        return out
    end
    raw = Symbolics.value(value)
    SymbolicUtils.iscall(raw) ||
        throw(ArgumentError("expected a finite harmonic dependence on time"))
    head = SymbolicUtils.operation(raw)
    args = map(Symbolics.wrap, SymbolicUtils.arguments(raw))
    if head in (sin, cos, exp)
        return harmonic_phase(head, only(args), time, relations)
    elseif head === (+) || head === (-)
        out = Dict{Number,Number}()
        for (index, argument) in enumerate(args), (f, c) in recurse(argument)
            sign = head === (-) && (length(args) == 1 || index > 1) ? -1 : 1
            add_scalar_harmonic!(out, f, sign * c, relations)
        end
        return out
    elseif head === (*)
        return foldl((a, b) -> convolve_scalar_harmonics(a, b, relations, remaining), (recurse(arg) for arg in args))
    elseif head === (/) && !frame_depends(last(args), time)
        inverse = harmonic_reciprocal(last(args), relations)
        return Dict{Number,Number}(f => c * inverse for (f, c) in recurse(first(args)))
    elseif head === (^)
        base, exponent = args
        power = Symbolics.value(exponent)
        if power isa Integer && power >= 0
            result = Dict{Number,Number}(0 => 1)
            factor = recurse(base)
            while power > 0
                isodd(power) && (result = convolve_scalar_harmonics(result, factor, relations, remaining))
                power >>= 1
                power > 0 && (factor = convolve_scalar_harmonics(factor, factor, relations, remaining))
            end
            return result
        end
    end
    throw(ArgumentError("expected a finite harmonic dependence on time"))
end

"""Extract scalar coefficients keyed by the signed frequency of `exp(-im * ν * time)`."""
function scalar_harmonics(value::Number, time; relations=Relations(), max_terms=4096)
    check_frame_variable(time, "time", relations)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    return extract_scalar_harmonics(value, time, relations, Ref(max_terms))
end

function harmonic_transition_context(template, relations, max_terms)
    scope = quantum_rewrite_relations(template, relations)
    boundaries = quantum_endpoint_data(template).inputs
    isempty(boundaries) && throw(ArgumentError("a harmonic operator must be an endomorphism"))
    identity_frame = foldl(*, (ordered_identity(boundary, scope) for boundary in boundaries))
    return _transition_context(retain_joint_scope(identity_frame, template.algebra), scope, max_terms)
end

"""Extract fixed operator coefficients keyed by signed frequency."""
function frame_harmonics(A::CanonicalExpr, time; relations=Relations(), max_terms=4096)
    check_frame_variable(time, "time", relations)
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    context = harmonic_transition_context(A, relations, max_terms)
    remaining = Ref(max_terms)
    words = transition_terms(context, A, 0)
    grouped = Dict{Number,CanonicalExpr}()
    for (weight, word) in words
        frame_depends(word.factors, time) &&
            throw(ArgumentError("harmonic decomposition requires time-independent operator words"))
        for (frequency, amplitude) in extract_scalar_harmonics(weight, time, context.relations, remaining)
            term = transition_assemble(context, [(amplitude, word)])
            grouped[frequency] = add_frame_coefficient(get(grouped, frequency, nothing), term)
        end
    end
    for frequency in collect(keys(grouped))
        terms = transition_terms(context, grouped[frequency], 0)
        if isempty(terms)
            delete!(grouped, frequency)
        else
            grouped[frequency] = transition_assemble(context, terms)
        end
    end
    return grouped
end

function reconstruct_harmonics(harmonics, time, template; relations=Relations())
    result = nothing
    for frequency in sort!(collect(keys(harmonics)); by=f -> (iszero(f) ? 0 : 1, string(f)))
        operator = harmonics[frequency]
        term = iszero(frequency) ? operator :
               (cos(frequency * time) - im * sin(frequency * time)) * operator
        result = add_frame_coefficient(result, term)
    end
    return frame_reconstruct((result,), 1, template; relations)
end
