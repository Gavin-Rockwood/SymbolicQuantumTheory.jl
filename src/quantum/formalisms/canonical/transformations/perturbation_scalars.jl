# Perturbative coefficients stay exact and unsimplified. Zero is decided by evaluating them at
# fixed high-precision points with a running rounding bound. No float enters a returned value.

const PERTURBATION_PRECISION = 256
# Apparent zeros are tried again here, where a small remainder of huge terms is still visible.
const PERTURBATION_RECHECK_PRECISION = 1024
# A value is clearly nonzero only if it exceeds its error bound by this factor.
const PERTURBATION_MARGIN = 1 << 20
const PERTURBATION_SMALL_NODES = 200
const PERTURBATION_POINTS = 16
const PERTURBATION_RANGES = ((1, 4), (8, 64), (100, 1000), (1000, 5000))

struct PerturbationUnsupported end
const PERTURBATION_UNSUPPORTED = PerturbationUnsupported()

struct PerturbationPoint
    index::Int
    cache::IdDict{Any,Any}
end

struct PerturbationScalars
    relations::Relations
    points::Vector{PerturbationPoint}
    verdicts::IdDict{Any,Symbol}
    unconfirmed::Vector{Number}
    exact::IdDict{Any,Nothing}
    constants::IdDict{Any,Bool}
    reduced::IdDict{Any,Any}
    gaps::IdDict{Any,Any}
    rechecks::Dict{Int,PerturbationPoint}
end

PerturbationScalars(relations::Relations) =
    PerturbationScalars(relations, [PerturbationPoint(i, IdDict{Any,Any}()) for i in 1:PERTURBATION_POINTS],
                        IdDict{Any,Symbol}(), Number[], IdDict{Any,Nothing}(), IdDict{Any,Bool}(),
                        IdDict{Any,Any}(), IdDict{Any,Any}(), Dict{Int,PerturbationPoint}())

perturbation_precise(f, bits=PERTURBATION_PRECISION) = setprecision(f, BigFloat, bits)

# Sample values depend only on the printed name and the point, never on a random stream.
function perturbation_hash(name)
    state = 0xcbf29ce484222325
    for byte in codeunits(name)
        state = (state ⊻ byte) * 0x00000100000001b3
    end
    return state
end

function perturbation_splitmix(state::UInt64)
    state += 0x9e3779b97f4a7c15
    mixed = (state ⊻ (state >> 30)) * 0xbf58476d1ce4e5b9
    mixed = (mixed ⊻ (mixed >> 27)) * 0x94d049bb133111eb
    return state, mixed ⊻ (mixed >> 31)
end

function perturbation_sample(s::PerturbationScalars, node, index)
    state = perturbation_hash(string(node)) ⊻ (UInt64(index) * 0xd1b54a32d192ed03)
    fraction = big(0)
    for _ in 1:4
        state, word = perturbation_splitmix(state)
        fraction = (fraction << 64) | word
    end
    state, word = perturbation_splitmix(state)
    low, high = PERTURBATION_RANGES[div(index - 1, 4) + 1]
    positive = mod1(index, 4) == 1 || exact_scalar_nonnegative(node, s.relations) === Established
    sign = positive ? 1 : index == 2 || isodd(word) ? -1 : 1
    if Symbolics.symtype(node) <: Integer
        # Large integers make accidental roots unlikely.
        low, high = 100low, 100high
        return Complex{BigFloat}(sign * (low + mod(fraction, high - low))), big(0.0)
    end
    value = sign * (low + (high - low) * ldexp(BigFloat(fraction), -256))
    return Complex{BigFloat}(value), eps(BigFloat) * abs(value)
end

# Plain symbols, symbolic function calls such as x(t), and indexed symbols.
function perturbation_atom(node)
    SymbolicUtils.issym(node) && return true
    SymbolicUtils.iscall(node) || return false
    method = SymbolicUtils.operation(node)
    method isa SymbolicUtils.BasicSymbolic && return true
    method === getindex || return false
    return perturbation_atom(first(SymbolicUtils.arguments(node)))
end

function perturbation_constant_value(literal)
    literal isa Complex && begin
        a, b = perturbation_constant_value(real(literal)), perturbation_constant_value(imag(literal))
        (a isa Tuple && b isa Tuple) || return PERTURBATION_UNSUPPORTED
        return complex(real(a[1]), real(b[1])), a[2] + b[2]
    end
    literal isa Union{Integer,Rational,Irrational} || return PERTURBATION_UNSUPPORTED
    value = BigFloat(literal)
    isfinite(value) || return nothing
    exact = !(literal isa Irrational) && value == literal
    return Complex{BigFloat}(value), exact ? big(0.0) : eps(BigFloat) * abs(value)
end

# Returns (value, absolute error bound), nothing outside the domain, or the unsupported marker.
function perturbation_evaluate(s::PerturbationScalars, point::PerturbationPoint, node)
    raw = scalar_raw(node)
    raw isa SymbolicUtils.BasicSymbolic || return perturbation_constant_value(raw)
    cached = get(point.cache, raw, missing)
    cached === missing || return cached
    result = if perturbation_atom(raw)
        Symbolics.symtype(raw) <: Real ? perturbation_sample(s, raw, point.index) : PERTURBATION_UNSUPPORTED
    else
        perturbation_evaluate_call(s, point, raw)
    end
    if result isa Tuple && !(isfinite(result[1]) && isfinite(result[2]))
        result = nothing
    end
    point.cache[raw] = result
    return result
end

function perturbation_evaluate_call(s, point, raw)
    SymbolicUtils.iscall(raw) || return PERTURBATION_UNSUPPORTED
    method = SymbolicUtils.operation(raw)
    method in ((+), (-), (*), (/), (//), (^), sqrt, exp, sin, cos, abs, real, imag, conj) ||
        return PERTURBATION_UNSUPPORTED
    arguments = SymbolicUtils.arguments(raw)
    values = Vector{Tuple{Complex{BigFloat},BigFloat}}(undef, length(arguments))
    outside = false
    for (i, argument) in pairs(arguments)
        result = perturbation_evaluate(s, point, argument)
        result === PERTURBATION_UNSUPPORTED && return result
        result === nothing ? (outside = true) : (values[i] = result)
    end
    outside && return nothing
    u = eps(BigFloat)
    if method === (+)
        total, bound, rounding = complex(big(0.0)), big(0.0), big(0.0)
        for (value, error) in values
            total += value
            bound += error
            rounding += abs(total)
        end
        return total, bound + u * rounding
    elseif method === (*)
        return foldl(perturbation_times, values)
    elseif method === (-)
        length(values) == 1 && return -values[1][1], values[1][2]
        total = values[1][1] - values[2][1]
        return total, values[1][2] + values[2][2] + u * abs(total)
    elseif method === (/) || method === (//)
        return perturbation_quotient(values[1], values[2])
    elseif method === (^)
        return perturbation_power(values[1], values[2], scalar_raw(arguments[2]))
    end
    value, error = only(values)
    method === sqrt && return perturbation_rational_power(value, error, 1 // 2)
    method === real && return Complex{BigFloat}(real(value)), error
    method === imag && return Complex{BigFloat}(imag(value)), error
    method === conj && return conj(value), error
    if method === abs
        magnitude = abs(value)
        return Complex{BigFloat}(magnitude), error + 2u * magnitude
    elseif method === exp
        result = exp(value)
        return result, abs(result) * (2expm1(error) + 4u)
    end
    result = method === sin ? sin(value) : cos(value)
    return result, 2error * exp(abs(imag(value)) + error) + 4u * abs(result)
end

function perturbation_times((a, da), (b, db))
    value = a * b
    return value, abs(a) * db + abs(b) * da + da * db + 2eps(BigFloat) * abs(value)
end

function perturbation_quotient((a, da), (b, db))
    magnitude = abs(b)
    magnitude > PERTURBATION_MARGIN * db || return nothing
    value = a / b
    return value, (da + abs(value) * db) / (magnitude - db) + 4eps(BigFloat) * abs(value)
end

perturbation_apparent_zero(value, error) = !(abs(value) > PERTURBATION_MARGIN * error)

perturbation_negative(value, error) = !perturbation_apparent_zero(value, error) && real(value) < 0 &&
    abs(imag(value)) <= PERTURBATION_MARGIN * error

function perturbation_integer_power(value, error, n::Integer)
    u = eps(BigFloat)
    if perturbation_apparent_zero(value, error)
        n < 0 && return nothing
        n == 0 && return complex(big(1.0)), big(0.0)
        # The first-order term vanishes at zero, so bound the whole neighbourhood.
        return value^n, (abs(value) + error)^n
    end
    result = value^n
    return result, abs(result) * (2abs(n) * (error / abs(value)) + u * (2abs(n) + 4))
end

function perturbation_rational_power(value, error, exponent::Rational)
    if perturbation_apparent_zero(value, error)
        exponent < 0 && return nothing
        return complex(big(0.0)), (abs(value) + error)^(BigFloat(exponent))
    end
    # These scalars are real and the package requires nonnegative radicands.
    perturbation_negative(value, error) && return nothing
    power = BigFloat(exponent)
    result = exponent == 1 // 2 ? sqrt(value) : exp(power * log(value))
    relative = 2abs(power) * (error / abs(value)) + 4eps(BigFloat) * (1 + abs(power * log(value)))
    return result, abs(result) * relative
end

function perturbation_power((a, da), (b, db), exponent)
    exponent isa Integer && return perturbation_integer_power(a, da, exponent)
    exponent isa Rational && isone(denominator(exponent)) &&
        return perturbation_integer_power(a, da, numerator(exponent))
    exponent isa Rational && return perturbation_rational_power(a, da, exponent)
    perturbation_apparent_zero(a, da) && return nothing
    if perturbation_negative(a, da)
        # Only an integer exponent, such as (-1)^n, is defined on a negative base.
        n = round(real(b))
        abs(b - n) <= db && PERTURBATION_MARGIN * db < 1 || return nothing
        return perturbation_integer_power(a, da, BigInt(n))
    end
    logarithm = log(a)
    result = exp(b * logarithm)
    relative = 2(abs(b) * (da / abs(a)) + abs(logarithm) * db) +
               4eps(BigFloat) * (1 + abs(b * logarithm))
    return result, abs(result) * (relative + relative^2)
end

# Whether a tree has no free symbols.
function perturbation_constant(s::PerturbationScalars, node)
    raw = scalar_raw(node)
    raw isa SymbolicUtils.BasicSymbolic || return true
    return get!(s.constants, raw) do
        !perturbation_atom(raw) && SymbolicUtils.iscall(raw) &&
            all(argument -> perturbation_constant(s, argument), SymbolicUtils.arguments(raw))
    end
end

# Count tree nodes, stopping as soon as the budget is spent.
function perturbation_nodes(value, budget)
    value isa Complex &&
        return perturbation_nodes(real(value), budget) + perturbation_nodes(imag(value), budget)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return 1
    count = 1
    for argument in SymbolicUtils.arguments(raw)
        count > budget && break
        count += perturbation_nodes(argument, budget - count)
    end
    return count
end

# Small enough to hand to symbolic expansion: few nodes and no explosive powers.
perturbation_small(value::Complex) = perturbation_small(real(value)) && perturbation_small(imag(value))
perturbation_small(value) =
    perturbation_nodes(value, PERTURBATION_SMALL_NODES) <= PERTURBATION_SMALL_NODES &&
    scalar_expansion_size(value, EXACT_SCALAR_EXPANSION_LIMIT) <= EXACT_SCALAR_EXPANSION_LIMIT

# Symbolics rational arithmetic can overflow. That reduction is then unavailable.
function perturbation_attempt(f)
    try
        return f()
    catch error
        error isa OverflowError || rethrow()
        return nothing
    end
end

# basis_reduce without cancelling fractions: polynomial gcds dominate the first call of a solve.
perturbation_expand(value) = basis_reduce(value)
function perturbation_expand(value::Symbolics.Num)
    reduced = Symbolics.simplify(value; expand=true, simplify_fractions=false)
    literal = Symbolics.value(reduced)
    return literal isa Number ? basis_reduce(literal) : reduced
end

perturbation_reduce(s::PerturbationScalars, value) =
    get!(() -> perturbation_attempt(() -> perturbation_expand(value)), s.reduced, value)

function perturbation_literal_zero(value)
    value === nothing && return false
    raw = scalar_raw(value)
    return raw isa Number && !(raw isa SymbolicUtils.BasicSymbolic) && iszero(raw)
end

function perturbation_verdict(s::PerturbationScalars, value::Symbolics.Num)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic || return iszero(raw) ? :zero : :nonzero
    return get!(() -> perturbation_decide(s, value, raw), s.verdicts, raw)
end

function perturbation_decide(s, value, raw)
    if perturbation_constant(s, raw)
        reduced = perturbation_reduce(s, value)
        # A literal can come from wrapped integer arithmetic, so it must match the evaluation.
        if reduced !== nothing && !(scalar_raw(reduced) isa SymbolicUtils.BasicSymbolic) &&
           perturbation_agrees(s, value, reduced)
            return iszero(scalar_raw(reduced)) ? :zero : :nonzero
        end
    end
    first_valid = nothing
    for point in s.points
        result = perturbation_evaluate(s, point, raw)
        result === PERTURBATION_UNSUPPORTED && break
        result === nothing && continue
        perturbation_apparent_zero(result...) || return :nonzero
        first_valid === nothing && (first_valid = point)
    end
    first_valid === nothing &&
        return perturbation_literal_zero(perturbation_reduce(s, value)) ? :zero : :nonzero
    perturbation_vanishes_precisely(s, first_valid.index, raw) || return :nonzero
    perturbation_confirmed_zero(s, value) || push!(s.unconfirmed, value)
    return :zero
end

function perturbation_vanishes_precisely(s, index, raw)
    point = get!(() -> PerturbationPoint(index, IdDict{Any,Any}()), s.rechecks, index)
    result = perturbation_precise(() -> perturbation_evaluate(s, point, raw), PERTURBATION_RECHECK_PRECISION)
    return !(result isa Tuple) || perturbation_apparent_zero(result...)
end

function perturbation_confirmed_zero(s, value)
    perturbation_small(value) || return false
    perturbation_literal_zero(perturbation_reduce(s, value)) && return true
    perturbation_literal_zero(perturbation_attempt(() -> reduce_exact_scalar(value, s.relations))) &&
        return true
    return perturbation_literal_zero(perturbation_attempt() do
        basis_reduce(Symbolics.simplify_fractions(value))
    end)
end

perturbation_zero(s::PerturbationScalars, value::Symbolics.Num) = perturbation_verdict(s, value) === :zero
perturbation_zero(s::PerturbationScalars, value::Complex) =
    perturbation_zero(s, real(value)) && perturbation_zero(s, imag(value))
perturbation_zero(s::PerturbationScalars, value) = iszero(value)

"""Whether an exact coefficient vanishes."""
perturbation_iszero(s::PerturbationScalars, value)::Bool =
    perturbation_precise(() -> perturbation_zero(s, value))

function perturbation_scan(s::PerturbationScalars, value, name)
    value isa AbstractFloat && throw(ArgumentError(
        "floating-point value $value in $name. Use an exact rational or a symbol, " *
        "and substitute numbers into the result afterwards"))
    if value isa Complex
        perturbation_scan(s, real(value), name)
        perturbation_scan(s, imag(value), name)
    elseif value isa Symbolics.Num
        perturbation_scan(s, Symbolics.value(value), name)
    elseif value isa AbstractArray
        foreach(entry -> perturbation_scan(s, entry, name), value)
    elseif value isa SymbolicUtils.BasicSymbolic && !haskey(s.exact, value)
        if SymbolicUtils.isconst(value)
            perturbation_scan(s, SymbolicUtils.unwrap_const(value), name)
        elseif SymbolicUtils.iscall(value)
            foreach(argument -> perturbation_scan(s, argument, name), SymbolicUtils.arguments(value))
        end
        s.exact[value] = nothing
    end
    return nothing
end

"""Reject floating-point literals anywhere inside a coefficient."""
perturbation_require_exact(s::PerturbationScalars, value, name) = perturbation_scan(s, value, name)

function perturbation_finite(value)
    is_concrete_scalar(value) && !isfinite(value) &&
        throw(ArgumentError("perturbation requires finite scalar coefficients"))
    return value
end

function perturbation_normal(s::PerturbationScalars, value)
    value isa Complex && begin
        a, b = perturbation_normal(s, real(value)), perturbation_normal(s, imag(value))
        return b isa Number && !(b isa Symbolics.Num) && iszero(b) ? a : complex(a, b)
    end
    if value isa Symbolics.Num
        raw = scalar_raw(value)
        raw isa SymbolicUtils.BasicSymbolic || return perturbation_finite(basis_reduce(raw))
        return perturbation_verdict(s, value) === :zero ? 0 : value
    end
    return perturbation_finite(basis_reduce(value))
end

"""Return `0` for a vanishing coefficient and leave any other symbolic one unsimplified."""
function perturbation_scalar(s::PerturbationScalars, value)
    value isa Number && perturbation_finite(value)
    perturbation_require_exact(s, value, "a coefficient")
    return perturbation_precise(() -> perturbation_normal(s, value))
end

function perturbation_first_value(s, value)
    for point in s.points
        result = perturbation_evaluate(s, point, value)
        result === PERTURBATION_UNSUPPORTED && return nothing
        result === nothing || return point, result
    end
    return nothing
end

# SymbolicUtils integer arithmetic can wrap silently, so compare a rewrite with its source.
function perturbation_agrees(s, value, rewritten)
    return perturbation_precise() do
        found = perturbation_first_value(s, value)
        found === nothing && return false
        point, (a, da) = found
        other = perturbation_evaluate(s, point, rewritten)
        other isa Tuple || return false
        b, db = other
        return abs(a - b) <= PERTURBATION_MARGIN * (da + db)
    end
end

function perturbation_make_gap(s, value)
    perturbation_small(value) || return perturbation_scalar(s, value)
    # Fractions are only cancelled to help an equation match.
    gap = perturbation_attempt() do
        transition_scalar(value, s.relations; reduce=perturbation_expand,
                          fractions=!isempty(s.relations.equations))
    end
    gap === nothing && return value
    # Equations change values on purpose. Without them a disagreement means the rewrite wrapped.
    if isempty(s.relations.equations) && value isa Symbolics.Num &&
       scalar_raw(value) isa SymbolicUtils.BasicSymbolic
        found = perturbation_precise(() -> perturbation_first_value(s, value))
        found === nothing || perturbation_agrees(s, value, gap) || return value
    end
    return gap
end

"""The expression used for an energy gap, honouring the supplied equations."""
perturbation_gap(s::PerturbationScalars, value) =
    get!(() -> perturbation_make_gap(s, value), s.gaps, value)

# Not being identically zero is not enough: a symbolic gap can vanish at particular parameters.
function perturbation_evidence(s, gap)
    gap isa Symbolics.Num && !perturbation_constant(s, gap) || return true
    transition_nonzero(gap, s.relations) && return true
    exact_scalar_nonzero(gap, s.relations) === Established && return true
    perturbation_small(gap) ||
        return exact_scalar_nonzero(-gap, s.relations) === Established
    isempty(s.relations.assumptions) && return false
    # The assumption may be written in the tidied or the cancelled form.
    tidy = perturbation_tidy(s, gap)
    tidy isa Symbolics.Num && transition_nonzero(tidy, s.relations) && return true
    cancelled = perturbation_attempt(() -> basis_reduce(Symbolics.simplify_fractions(gap)))
    return cancelled isa Symbolics.Num && transition_nonzero(cancelled, s.relations)
end

"""Classify a divisor as `:zero`, `:nonzero` or `:unknown`."""
function perturbation_classify(s::PerturbationScalars, value)
    if value isa Complex && !is_concrete_scalar(value)
        parts = (perturbation_classify(s, real(value)), perturbation_classify(s, imag(value)))
        :nonzero in parts && return :nonzero
        return all(==(:zero), parts) ? :zero : :unknown
    end
    gap = perturbation_gap(s, value)
    perturbation_iszero(s, gap) && return :zero
    if gap isa Complex && !is_concrete_scalar(gap)
        return perturbation_classify(s, gap)
    end
    is_concrete_scalar(gap) && !isfinite(gap) &&
        throw(ArgumentError("a perturbative energy gap must be finite"))
    return perturbation_evidence(s, gap) ? :nonzero : :unknown
end

# Ordinary `inv` would return floats for irrational and integer complex gaps.
perturbation_inverse(gap::Union{Integer,Rational}) = inv(basis_widen(gap) // 1)
perturbation_inverse(gap::Irrational) = 1 / Symbolics.Num(gap)
perturbation_inverse(gap::Symbolics.Num) = inv(gap)
function perturbation_inverse(gap::Complex)
    a, b = real(gap), imag(gap)
    if a isa Union{Integer,Rational} && b isa Union{Integer,Rational}
        return inv(complex(basis_widen(a) // 1, basis_widen(b) // 1))
    end
    a, b = map(part -> part isa Irrational ? Symbolics.Num(part) : part, (a, b))
    norm = a * a + b * b
    return complex(a / norm, -b / norm)
end

"""Divide exactly by a gap."""
function perturbation_divide(s::PerturbationScalars, value, raw)
    gap = perturbation_gap(s, raw)
    perturbation_iszero(s, gap) && throw(ArgumentError("zero divisor in perturbative reduction"))
    return perturbation_scalar(s, value * perturbation_inverse(gap))
end

"""A magnitude at the first usable evaluation point, for grouping only."""
function perturbation_fingerprint(s::PerturbationScalars, value)
    return perturbation_precise() do
        real_part, imaginary_part = value isa Complex ? (real(value), imag(value)) : (value, 0)
        for point in s.points
            a = perturbation_evaluate(s, point, real_part)
            b = perturbation_evaluate(s, point, imaginary_part)
            (a === PERTURBATION_UNSUPPORTED || b === PERTURBATION_UNSUPPORTED) && return nothing
            (a === nothing || b === nothing) && continue
            return Float64(abs(a[1] + im * b[1]))
        end
        return nothing
    end
end

"""Whether two coefficients are equal or opposite."""
perturbation_same_up_to_sign(s::PerturbationScalars, a, b) =
    perturbation_iszero(s, basis_widen(a) - basis_widen(b)) ||
    perturbation_iszero(s, basis_widen(a) + basis_widen(b))

"""Simplify a small coefficient for output, keeping it unchanged if that cannot be checked."""
function perturbation_tidy(s::PerturbationScalars, value)
    if value isa Complex
        a, b = perturbation_tidy(s, real(value)), perturbation_tidy(s, imag(value))
        return b isa Number && !(b isa Symbolics.Num) && iszero(b) ? a : complex(a, b)
    end
    value isa Symbolics.Num || return basis_reduce(value)
    scalar_raw(value) isa SymbolicUtils.BasicSymbolic || return basis_reduce(scalar_raw(value))
    perturbation_small(value) || return value
    reduced = perturbation_reduce(s, value)
    reduced === nothing && return value
    return perturbation_agrees(s, value, reduced) ? reduced : value
end
