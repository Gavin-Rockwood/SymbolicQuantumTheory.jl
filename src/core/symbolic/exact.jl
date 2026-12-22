# The scalar vocabulary shared by exact reduction and numerical evaluation.
# Decline unknown function heads before handing a tree to Symbolics.
scalar_raw(value) = value
scalar_raw(value::Symbolics.Num) = scalar_raw(Symbolics.value(value))
function scalar_raw(value::SymbolicUtils.BasicSymbolic)
    SymbolicUtils.isconst(value) && return SymbolicUtils.unwrap_const(value)
    # Symbolics stores irrational literals as identity calls to retain precision.
    if SymbolicUtils.iscall(value) && SymbolicUtils.operation(value) === identity
        arguments = SymbolicUtils.arguments(value)
        if length(arguments) == 1 && SymbolicUtils.isconst(only(arguments))
            literal = SymbolicUtils.unwrap_const(only(arguments))
            literal isa Irrational && return literal
        end
    end
    return value
end

function scalar_square_root_operand(value)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return nothing
    method = SymbolicUtils.operation(raw)
    arguments = SymbolicUtils.arguments(raw)
    method === sqrt && return only(arguments)
    method === (^) && isequal(scalar_raw(last(arguments)), 1 // 2) && return first(arguments)
    return nothing
end

function scalar_real_power_exponent(value)
    raw = scalar_raw(value)
    return raw isa Union{Integer,Rational} && !(raw isa Bool) ||
           raw isa SymbolicUtils.BasicSymbolic && Symbolics.symtype(raw) <: Real
end

function exact_scalar_nonzero(value, relations)
    raw = scalar_raw(value)
    raw isa Real && return iszero(raw) ? Contradicted : Established
    subject = raw isa SymbolicUtils.BasicSymbolic ? Symbolics.wrap(raw) : raw
    status = condition_status(Assumption(subject, Nonzero()), relations)
    status === Unresolved || return status
    radicand = scalar_square_root_operand(raw)
    radicand === nothing || return exact_scalar_nonzero(radicand, relations)
    if raw isa SymbolicUtils.BasicSymbolic
        if SymbolicUtils.iscall(raw)
            method = SymbolicUtils.operation(raw)
            method === exp && return Established
            if method === (^)
                base, exponent = SymbolicUtils.arguments(raw)
                scalar_real_power_exponent(exponent) &&
                    exact_scalar_nonzero(base, relations) === Established &&
                    return Established
            end
            if method in ((*), (/))
                all(arg -> exact_scalar_nonzero(arg, relations) === Established,
                    SymbolicUtils.arguments(raw)) && return Established
            end
        end
    end
    return status
end

function exact_scalar_nonnegative(value, relations)
    raw = scalar_raw(value)
    raw isa Real && return raw >= 0 ? Established : Contradicted
    status = condition_status(Assumption(Symbolics.wrap(raw), Nonnegative()), relations)
    status === Unresolved || return status
    if raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw)
        method, arguments = SymbolicUtils.operation(raw), SymbolicUtils.arguments(raw)
        if method in ((*), (/))
            all(arg -> exact_scalar_positive(arg, relations), arguments) && return Established
        elseif method === (^)
            base, exponent = arguments
            scalar_real_power_exponent(exponent) && exact_scalar_positive(base, relations) &&
                return Established
        end
    end
    return status
end

exact_scalar_positive(value, relations) =
    exact_scalar_nonnegative(value, relations) === Established &&
    exact_scalar_nonzero(value, relations) === Established

positive_scalar_power_base(value, relations) = exact_scalar_positive(value, relations)

function require_numeric_nonzero(value, relations)
    status = exact_scalar_nonzero(value, relations)
    status === Contradicted && throw(DomainError(Symbolics.wrap(value), "division requires a nonzero denominator"))
    return status === Established
end

function scalar_tree_condition(status, assumption, requirements)
    status === Established && return true
    (status === Contradicted || requirements === nothing) && return false
    push!(requirements, assumption)
    return true
end

supported_scalar_tree(value::Symbolics.Num, relations; kwargs...) =
    supported_scalar_tree(scalar_raw(value), relations; kwargs...)

function supported_scalar_tree(value::SymbolicUtils.BasicSymbolic, relations;
                               closed=false, requirements=nothing)
    raw = scalar_raw(value)
    raw === value || return supported_scalar_tree(raw, relations; closed, requirements)
    SymbolicUtils.issym(raw) && return !closed
    SymbolicUtils.iscall(raw) || return false

    method = SymbolicUtils.operation(raw)
    method in ((+), (-), (*), (/), (^), sqrt, sin, cos, exp, real, imag, conj) || return false
    arguments = SymbolicUtils.arguments(raw)
    all(arg -> supported_scalar_tree(arg, relations; closed, requirements), arguments) || return false
    if method === (^)
        exponent = scalar_raw(last(arguments))
        if exponent isa Integer && !(exponent isa Bool)
            exponent >= 0 && return true
        elseif scalar_real_power_exponent(exponent) &&
               positive_scalar_power_base(first(arguments), relations)
            return true
        elseif !(exponent isa Rational && exponent == 1 // 2)
            return false
        end
    end
    if method === sqrt || (method === (^) && scalar_raw(last(arguments)) == 1 // 2)
        operand = scalar_raw(first(arguments))
        status = exact_scalar_nonnegative(operand, relations)
        status === Established && return true
        if closed && status === Contradicted
            throw(DomainError(operand, "a real square root requires a nonnegative argument"))
        end
        status === Contradicted && return false
        return scalar_tree_condition(status, Assumption(Symbolics.wrap(operand), Nonnegative()), requirements)
    elseif method === (/) || method === (^)
        denominator = method === (/) ? last(arguments) : first(arguments)
        closed && return require_numeric_nonzero(denominator, relations)
        status = exact_scalar_nonzero(denominator, relations)
        status === Established && return true
        status === Contradicted && return false
        radicand = scalar_square_root_operand(denominator)
        target = radicand === nothing ? denominator : radicand
        assumption = Assumption(Symbolics.wrap(scalar_raw(target)), Nonzero())
        return scalar_tree_condition(status, assumption, requirements)
    end
    return true
end

supported_scalar_tree(value::Union{Integer,Rational,AbstractFloat,Irrational}, relations; kwargs...) = true
supported_scalar_tree(value::Complex, relations; kwargs...) =
    supported_scalar_tree(real(value), relations; kwargs...) &&
    supported_scalar_tree(imag(value), relations; kwargs...)
supported_scalar_tree(value, relations; kwargs...) = false

const EXACT_SCALAR_EXPANSION_LIMIT = 4096

# Count distributive terms conservatively and stop before any large arithmetic.
function scalar_expansion_size(value, limit)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(raw) || return 1
    method = SymbolicUtils.operation(raw)
    arguments = SymbolicUtils.arguments(raw)
    if method in ((+), (-), (*))
        size = method === (*) ? 1 : 0
        for argument in arguments
            count = scalar_expansion_size(argument, limit)
            size = method === (*) ? size * count : size + count
            size > limit && return limit + 1
        end
        return size
    elseif method === (^)
        base, exponent = arguments
        count = scalar_expansion_size(base, limit)
        power = scalar_raw(exponent)
        if power isa Integer && power > 0 && count > 1
            power > ndigits(limit; base=2) && return limit + 1
            size = 1
            for _ in 1:power
                size *= count
                size > limit && return limit + 1
            end
            return size
        end
        return count
    end
    # Expansion may also visit arguments below an elementary function or fraction.
    return maximum(argument -> scalar_expansion_size(argument, limit), arguments; init=1)
end

scalar_call_is(value, method) =
    value isa SymbolicUtils.BasicSymbolic && SymbolicUtils.iscall(value) &&
    SymbolicUtils.operation(value) === method

function scalar_power_parts(raw)
    if scalar_call_is(raw, ^)
        base, exponent = SymbolicUtils.arguments(raw)
        scalar_real_power_exponent(exponent) && return (base, scalar_raw(exponent))
    elseif scalar_call_is(raw, sqrt)
        return (only(SymbolicUtils.arguments(raw)), 1 // 2)
    end
    return nothing
end

function combine_scalar_exponents(op, left, right)
    exact = Union{Integer,Rational}
    if left isa exact && right isa exact
        result = op(Rational{BigInt}(left), Rational{BigInt}(right))
        num, den = numerator(result), denominator(result)
        typemin(Int) <= num <= typemax(Int) && den <= typemax(Int) || return nothing
        return den == 1 ? Int(num) : Int(num) // Int(den)
    end
    # Single symbolic exponent atoms need no arithmetic on stored
    # coefficients and can safely use Julia's native Symbolics operations.
    atom(value) = value isa exact || value isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(value)
    atom(left) && atom(right) || return nothing
    return op(Symbolics.wrap(left), Symbolics.wrap(right))
end

function simplify_positive_power_identity(value, relations)
    raw = scalar_raw(value)
    outer = scalar_power_parts(raw)
    if outer !== nothing
        inner = scalar_power_parts(first(outer))
        inner === nothing && return value
        base, left = inner
        right, operation = last(outer), (*)
    elseif scalar_call_is(raw, /)
        numerator, denominator = SymbolicUtils.arguments(raw)
        num, den = map(scalar_power_parts, (numerator, denominator))
        num === nothing && den === nothing && return value
        base, left = num === nothing ? (numerator, 1) : num
        other, right = den === nothing ? (denominator, 1) : den
        isequal(base, other) || return value
        operation = (-)
    else
        return value
    end
    positive_scalar_power_base(base, relations) || return value
    exponent = combine_scalar_exponents(operation, left, right)
    exponent === nothing && return value
    iszero(exponent) && return 1
    wrapped = Symbolics.wrap(base)
    isone(exponent) && return wrapped
    exponent isa Integer && SymbolicUtils.issym(base) && return wrapped ^ exponent
    return Symbolics.Num(SymbolicUtils.term(^, scalar_raw(base), scalar_raw(exponent); type=Real))
end

function scalar_root_fraction(term)
    scalar_call_is(term, /) || return nothing
    numerator, denominator = SymbolicUtils.arguments(term)
    radicand = scalar_square_root_operand(denominator)
    return radicand === nothing ? nothing : (numerator, radicand)
end

function scalar_without_root(term, radicand)
    factors = scalar_call_is(term, *) ? SymbolicUtils.arguments(term) : (term,)
    index = findfirst(factor -> isequal(scalar_square_root_operand(factor), radicand), factors)
    index === nothing && return nothing
    return prod((Symbolics.wrap(factors[i]) for i in eachindex(factors) if i != index); init=1)
end

# Restrict absorption to exact monomials whose quotient cancels. Compute
# the new literal in wider arithmetic before building a Symbolics term.
function scalar_linear_monomial(value)
    raw = scalar_raw(value)
    raw isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(raw) && return (1, raw)
    scalar_call_is(raw, *) || return nothing
    factors = SymbolicUtils.arguments(raw)
    length(factors) == 2 || return nothing
    for (factor, symbol) in (Tuple(factors), reverse(Tuple(factors)))
        coefficient = scalar_raw(factor)
        coefficient isa Union{Integer,Rational} &&
            symbol isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(symbol) &&
            return (coefficient, symbol)
    end
    return nothing
end

function absorb_scalar_root(residual, radicand, relations)
    scalar_call_is(radicand, /) || return nothing
    rnum, rden = SymbolicUtils.arguments(radicand)
    n, a, b = map(scalar_linear_monomial, (residual, rnum, rden))
    (n === nothing || a === nothing || b === nothing) && return nothing
    isequal(last(n), last(a)) && !iszero(first(a)) || return nothing
    exact_scalar_positive(radicand, relations) || return nothing
    direction = if exact_scalar_nonnegative(residual, relations) === Established
        1
    elseif first(n) < 0 && exact_scalar_nonnegative(last(n), relations) === Established
        -1
    else
        return nothing
    end
    coefficient = Rational{BigInt}(first(n))^2 * Rational{BigInt}(first(b)) / Rational{BigInt}(first(a))
    root = scalar_monomial_root(coefficient, (last(n), last(b)))
    return root === nothing ? nothing : direction * root
end

function scalar_monomial_root(coefficient, symbols)
    num, den = numerator(coefficient), denominator(coefficient)
    typemin(Int) <= num <= typemax(Int) && den <= typemax(Int) || return nothing
    scale = den == 1 ? Int(num) : Int(num) // Int(den)
    return sqrt(scale * prod(Symbolics.wrap, symbols))
end

function absorb_matched_square_root(value, relations; literal_scale)
    raw = scalar_raw(value)
    scalar_call_is(raw, *) || return value
    factors = SymbolicUtils.arguments(raw)
    for factor in factors
        radicand = scalar_square_root_operand(factor)
        radicand === nothing && continue
        weight = scalar_without_root(raw, radicand)
        if !literal_scale && scalar_call_is(radicand, /)
            _, denominator = SymbolicUtils.arguments(radicand)
            scale, divisor = map(scalar_linear_monomial, (weight, denominator))
            (scale === nothing || divisor === nothing || !isequal(last(scale), last(divisor))) && continue
            product = weight * Symbolics.wrap(radicand)
            residual = Symbolics.simplify(product; expand=true, simplify_fractions=false)
            return something(absorb_scalar_root(residual, radicand, relations), value)
        end
        coefficient = scalar_raw(weight)
        literal_scale && coefficient isa Union{Integer,Rational} &&
            scalar_call_is(radicand, *) || continue
        magnitude = Rational{BigInt}(coefficient)^2
        symbols = SymbolicUtils.BasicSymbolic[]
        for atom in SymbolicUtils.arguments(radicand)
            raw_atom = scalar_raw(atom)
            if raw_atom isa Union{Integer,Rational}
                magnitude *= Rational{BigInt}(raw_atom)
            elseif raw_atom isa SymbolicUtils.BasicSymbolic && SymbolicUtils.issym(raw_atom)
                push!(symbols, raw_atom)
            else
                return value
            end
        end
        length(symbols) == 2 && exact_scalar_positive(radicand, relations) || continue
        root = scalar_monomial_root(magnitude, symbols)
        return root === nothing ? value : sign(coefficient) * root
    end
    return value
end

function normalize_scalar_square_products(value, relations; literal_scale)
    raw = scalar_raw(value)
    scalar_call_is(raw, +) || return absorb_matched_square_root(value, relations; literal_scale)
    terms = SymbolicUtils.arguments(raw)
    reduced = map(terms) do term
        absorb_matched_square_root(Symbolics.wrap(term), relations; literal_scale)
    end
    all(isequal(scalar_raw(a), b) for (a, b) in zip(reduced, terms)) && return value
    return sum(reduced)
end

function normalize_scalar_root_fraction(numerator, radicand, relations)
    scalar_expansion_size(numerator, EXACT_SCALAR_EXPANSION_LIMIT) <= EXACT_SCALAR_EXPANSION_LIMIT ||
        return nothing
    numerator = scalar_raw(Symbolics.simplify(numerator; expand=true, simplify_fractions=false))
    parts = scalar_call_is(numerator, +) ? SymbolicUtils.arguments(numerator) : (numerator,)
    outside, residual = 0, 0
    for part in parts
        factor = scalar_without_root(part, radicand)
        if factor === nothing
            residual += Symbolics.wrap(part)
        else
            outside += factor
        end
    end
    iszero(residual) && return outside
    absorbed = absorb_scalar_root(residual, radicand, relations)
    return outside + (absorbed === nothing ? residual / sqrt(Symbolics.wrap(radicand)) : absorbed)
end

# Collect only terms with the same existing symbolic root denominator.
# Unrelated groups and terms keep their own denominators and guards.
function collect_scalar_root_fraction(raw, relations)
    fraction = scalar_root_fraction(raw)
    if fraction !== nothing
        numerator, radicand = fraction
        scalar_raw(radicand) isa SymbolicUtils.BasicSymbolic || return nothing
        return normalize_scalar_root_fraction(Symbolics.wrap(numerator), radicand, relations)
    end
    scalar_call_is(raw, +) || return nothing
    terms = SymbolicUtils.arguments(raw)
    groups = Dict{SymbolicUtils.BasicSymbolic,Any}()
    other = Any[]
    for term in terms
        fraction = scalar_root_fraction(term)
        if fraction !== nothing && scalar_raw(last(fraction)) isa SymbolicUtils.BasicSymbolic
            numerator, radicand = fraction
            groups[radicand] = get(groups, radicand, 0) + Symbolics.wrap(numerator)
        else
            push!(other, term)
        end
    end
    isempty(groups) && return nothing
    outside = 0
    for term in other
        match = nothing
        factor = nothing
        for radicand in keys(groups)
            candidate = scalar_without_root(term, radicand)
            candidate === nothing && continue
            if match !== nothing
                match = nothing
                break
            end
            match, factor = radicand, candidate
        end
        if match === nothing
            outside += Symbolics.simplify(Symbolics.wrap(term); expand=true, simplify_fractions=false)
        else
            groups[match] += factor * Symbolics.wrap(match)
        end
    end
    for (radicand, numerator) in groups
        reduced = normalize_scalar_root_fraction(numerator, radicand, relations)
        reduced === nothing && return nothing
        outside += reduced
    end
    return outside
end

"""
    reduce_exact_scalar(value, relations=Relations())

Expand and simplify a supported scalar coefficient exactly when the rewrite
preserves its domain. Keep guarded and unsupported expressions intact.
"""
reduce_exact_scalar(value, relations::Relations=Relations()) = value

reduce_exact_scalar(value::Rational, relations::Relations=Relations()) =
    isone(denominator(value)) ? numerator(value) : value

function reduce_exact_scalar(value::Complex, relations::Relations=Relations(); expand::Bool=true)
    a = Symbolics.simplify(real(value), relations; expand)
    b = Symbolics.simplify(imag(value), relations; expand)
    iszero(b) && return a
    return isequal(a, real(value)) && isequal(b, imag(value)) ? value : complex(a, b)
end

function reduce_exact_scalar(value::Symbolics.Num, relations::Relations=Relations(); expand::Bool=true)
    raw = scalar_raw(value)
    raw isa Number && return reduce_exact_scalar(raw, relations)
    SymbolicUtils.iscall(raw) || return value
    requirements = nothing
    if !supported_scalar_tree(raw, relations)
        requirements = Set{Assumption}()
        supported_scalar_tree(raw, relations; requirements) || return value
    end
    method = SymbolicUtils.operation(raw)
    if method in (sqrt, sin, cos, exp)
        argument = scalar_raw(only(SymbolicUtils.arguments(raw)))
        argument isa ExactRealLiteral && return exact_scalar_call(method, argument)
    end
    size = scalar_expansion_size(raw, EXACT_SCALAR_EXPANSION_LIMIT)
    allow_expansion = expand && size <= EXACT_SCALAR_EXPANSION_LIMIT
    use_positive_rules = allow_expansion && !isempty(relations.assumptions)
    collected = use_positive_rules ? collect_positive_rational_powers(value, relations) : value
    result = if !isequal(collected, value)
        collected
    elseif allow_expansion
        collect_scalar_root_fraction(raw, relations)
    else
        nothing
    end
    if result === nothing
        if use_positive_rules && has_compact_product_power(value, relations)
            result = value
        else
            expand_tree = allow_expansion && (size > 1 || method in ((*), (^)))
            result = Symbolics.simplify(value; expand=expand_tree, simplify_fractions=false)
        end
    end
    if use_positive_rules
        result = normalize_scalar_square_products(result, relations; literal_scale=false)
        # The preceding pass may turn staged terms into the same radical.
        result = normalize_scalar_square_products(result, relations; literal_scale=true)
    end
    isequal(result, value) && return value
    # Expansion itself can cancel reciprocal factors or powers of roots. Accept
    # the result only if all unresolved requirements still hold on both trees.
    if requirements === nothing
        supported_scalar_tree(result, relations) || return value
    else
        remaining = Set{Assumption}()
        supported_scalar_tree(result, relations; requirements=remaining) &&
            remaining == requirements || return value
    end
    literal = scalar_raw(result)
    literal isa Number && return reduce_exact_scalar(literal, relations)
    return result
end

Symbolics.simplify(value::Symbolics.Num, relations::Relations; expand::Bool=true) =
    reduce_exact_scalar(value, relations; expand)

Symbolics.simplify(value::Number, relations::Relations; expand::Bool=true) =
    value isa Complex ? reduce_exact_scalar(value, relations; expand) : reduce_exact_scalar(value, relations)

const ExactRealLiteral = Union{Integer,Rational,Irrational}
const HeldScalarFunction = Union{typeof(sqrt),typeof(sin),typeof(cos),typeof(exp)}

"""
    exact_scalar_call(f, value)

Keep supported elementary calls exact on exact real inputs. Ordinary
floating-point inputs and non-scalar dispatch keep native Julia behavior.
"""
exact_scalar_call(f, value) = f(value)

held_scalar_call(f, value) = f(Symbolics.Num(value))

exact_scalar_call(::typeof(exp), value::ExactRealLiteral) =
    iszero(value) ? 1 : held_scalar_call(exp, value)

function exact_scalar_call(::typeof(cos), value::ExactRealLiteral)
    iszero(value) && return 1
    if value < 0
        magnitude = try
            -value
        catch error
            error isa OverflowError || rethrow()
            value
        end
        return held_scalar_call(cos, magnitude)
    end
    return held_scalar_call(cos, value)
end

function exact_scalar_call(::typeof(sin), value::ExactRealLiteral)
    iszero(value) && return 0
    if value < 0
        magnitude = try
            -value
        catch error
            error isa OverflowError || rethrow()
            value
        end
        magnitude > 0 && return -held_scalar_call(sin, magnitude)
    end
    return held_scalar_call(sin, value)
end

function exact_scalar_call(::typeof(sqrt), value::Integer)
    value >= 0 || throw(DomainError(value, "a real square root requires a nonnegative argument"))
    root = isqrt(value)
    return root * root == value ? root : held_scalar_call(sqrt, value)
end

function exact_scalar_call(::typeof(sqrt), value::Rational)
    value >= 0 || throw(DomainError(value, "a real square root requires a nonnegative argument"))
    a, b = isqrt(numerator(value)), isqrt(denominator(value))
    return a * a == numerator(value) && b * b == denominator(value) ?
           reduce_exact_scalar(a // b) : held_scalar_call(sqrt, value)
end

exact_scalar_call(::typeof(sqrt), value::Irrational) = held_scalar_call(sqrt, value)

function exact_scalar_call(f::HeldScalarFunction, value::Symbolics.Num)
    raw = scalar_raw(value)
    return raw isa Real ? exact_scalar_call(f, raw) : f(value)
end

function exact_scalar_call(::typeof(exp), value::Complex)
    a, b = real(value), imag(value)
    if is_concrete_scalar(value) && (a isa AbstractFloat || b isa AbstractFloat)
        return exp(value)
    end
    radius = exact_scalar_call(exp, a)
    return reduce_exact_scalar(complex(radius * exact_scalar_call(cos, b),
                                       radius * exact_scalar_call(sin, b)))
end

function exact_scalar_call(f::Union{typeof(sin),typeof(cos)}, value::Complex)
    a, b = real(value), imag(value)
    if is_concrete_scalar(value) && (a isa AbstractFloat || b isa AbstractFloat)
        return f(value)
    end
    forward, backward = exact_scalar_call(exp, b), exact_scalar_call(exp, -b)
    even, odd = (1 // 2) * (forward + backward), (1 // 2) * (forward - backward)
    c, s = exact_scalar_call(cos, a), exact_scalar_call(sin, a)
    result = f === cos ? complex(c * even, -s * odd) : complex(s * even, c * odd)
    return reduce_exact_scalar(result)
end
