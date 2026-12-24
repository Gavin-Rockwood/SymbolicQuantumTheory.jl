function checked_mode_angle(angle)
    literal = scalar_raw(angle)
    if angle isa Symbolics.Num && literal isa SymbolicUtils.BasicSymbolic && belongs(angle, RealField())
        return angle
    end
    literal isa Real && !(literal isa Bool) && isfinite(literal) ||
        throw(ArgumentError("the exchange angle must be a finite real or a formal real scalar"))
    check_defining_data(literal)
    return literal
end

function iszero_mode_angle(angle)
    literal = scalar_raw(angle)
    return literal isa Real && iszero(literal)
end

# Julia's usual π/2 and -π expressions are machine literals. Compare
# exactly to those literals, never to a neighborhood around them.
function mode_quarter_turns(angle)
    iszero(angle) && return 0
    (angle === π || angle == Float64(π) || angle == -Float64(π)) && return 2
    angle == π / 2 && return 1
    angle == -π / 2 && return -1
    return nothing
end

function mode_phase(angle, exponent::Integer)
    angle = checked_mode_angle(angle)
    iszero(exponent) && return 1
    if angle isa Symbolics.Num
        if exponent < 0
            opposite = -exponent
            opposite > 0 || (opposite = -big(exponent))
            return conjugated_scalar(mode_phase(angle, opposite))
        end
        # A symbolic value can store a large exact exponent when the
        # prefix count exceeds the range of native immutable integers.
        count = exponent isa BigInt ? Symbolics.Num(exponent) : exponent
        return Point(mode_phase, (angle, count), ComplexField(), (UnitModulus(),))
    end
    turns = mode_quarter_turns(angle)
    turns === nothing || return (1, im, -1, -im)[Int(mod(turns * mod(exponent, 4), 4)) + 1]
    argument = float(angle) * exponent
    if isfinite(argument)
        return cis(argument)
    end
    return cis(float(angle)) ^ exponent
end

mode_phase(angle, exponent::Symbolics.Num) = mode_phase(angle, scalar_raw(exponent)::Integer)

operation_requirements(::typeof(mode_phase), arguments::Tuple) =
    (Assumption(first(arguments), Membership(RealField())),)

rebuild_constructed(::typeof(mode_phase), ::Point, arguments, relations) = mode_phase(arguments...)
construct_core_term(::typeof(mode_phase), arguments::Tuple{Any,Any}) = mode_phase(arguments...)
rebuild_sum_point(::typeof(mode_phase), ::Point, arguments) = mode_phase(arguments...)

function simplify_scalar_point(::typeof(mode_phase), value, relations, max_terms)
    angle, exponent = value.arguments
    related = related_quantum_scalar(angle, relations)
    return isequal(related, angle) ? value : mode_phase(related, exponent)
end

function show_constructed(io::IO, ::typeof(mode_phase), value::Point)
    angle, exponent = value.arguments
    print(io, "cis(")
    show(io, exponent)
    print(io, " * ")
    show(io, angle)
    return print(io, ')')
end

function show_latex_point(io, ::typeof(mode_phase), value::Point)
    angle, exponent = value.arguments
    print(io, raw"\exp\!\left(\mathrm{i}\,")
    show_latex_atom(io, exponent)
    print(io, raw"\,")
    show_latex_atom(io, angle)
    return print(io, raw"\right)")
end
