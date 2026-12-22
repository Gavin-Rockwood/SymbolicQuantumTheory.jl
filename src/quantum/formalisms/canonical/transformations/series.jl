add_frame_coefficient(::Nothing, right) = right
add_frame_coefficient(left, ::Nothing) = left
add_frame_coefficient(::Nothing, ::Nothing) = nothing
add_frame_coefficient(left, right) = left + right

frame_term_count(value, limit) = 1
frame_term_count(value::CanonicalExpr, limit) = expansion_term_count(value, limit)

function charge_frame_terms!(remaining, degree, factors...; copies=1)
    try
        terms = copies
        for factor in factors
            terms <= remaining[] || throw(ArgumentError("term limit"))
            terms *= frame_term_count(factor, div(remaining[], terms))
        end
        terms <= remaining[] || throw(ArgumentError("term limit"))
        remaining[] -= terms
    catch error
        error isa ArgumentError || rethrow()
        throw(ArgumentError("the frame expansion exceeds max_terms at degree $degree"))
    end
end

frame_connection(value, hbar) = (im * hbar) * value
frame_connection(value::CanonicalExpr, hbar) = im * QExpr(hbar) * value

function divide_frame_coefficient(value, divisor, order)
    divisor == 1 && return value
    return (1 // divisor) * value
end

function divide_frame_coefficient(value::AbstractMatrix{T}, divisor, order) where
         {T<:Union{Integer,Rational,Complex{<:Union{Integer,Rational}}}}
    divisor == 1 && return value
    weight = order > 20 ? big(1) // divisor : 1 // divisor
    return weight * value
end

function check_frame_order(order, max_terms)
    0 <= order <= 33 || throw(ArgumentError("the frame expansion order must be between 0 and 33"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
end

"""
    frame_coefficients(A, S, order, bracket; derivative=nothing, hbar=1,
                       normalize=(value, degree) -> value, max_terms=4096,
                       degree_bracket=false)

Expand conjugation by `exp(S)` through total degree `order`. The tuples
`A` and `S` start at degree zero and one, respectively. Supply a tuple
of generator derivatives starting at degree one for the Hamiltonian
connection. Missing coefficients are represented by `nothing`. With
`degree_bracket=true`, pass the output degree to `bracket` as its third argument.
"""
function frame_coefficients(A::Tuple, S::Tuple, order::Integer, bracket;
                            derivative=nothing, hbar=1, normalize=(value, degree) -> value,
                            max_terms::Integer=4096, degree_bracket::Bool=false)
    check_frame_order(order, max_terms)
    derivative === nothing || derivative isa Tuple ||
        throw(ArgumentError("the generator derivative coefficients must be a tuple"))
    remaining = Ref(max_terms)
    result = Any[nothing for _ in 0:order]

    function accumulate(seed, first_degree, connection)
        layer = Any[nothing for _ in 0:order]
        for (index, value) in enumerate(seed)
            degree = index + first_degree - 1
            degree > order && break
            value === nothing && continue
            charge_frame_terms!(remaining, degree, value)
            layer[degree + 1] = value
        end
        for depth in 0:(order - first_degree)
            any(!isnothing, layer) || break
            for degree in (first_degree + depth):order
                value = layer[degree + 1]
                value === nothing && continue
                weighted = connection ? frame_connection(value, hbar) : value
                combined = add_frame_coefficient(result[degree + 1], weighted)
                result[degree + 1] = normalize(combined, degree)
            end
            next = Any[nothing for _ in 0:order]
            for degree in (first_degree + depth + 1):order
                for j in 1:min(length(S), degree)
                    s, value = S[j], layer[degree - j + 1]
                    (s === nothing || value === nothing) && continue
                    charge_frame_terms!(remaining, degree, s, value; copies=2)
                    commutator_value = degree_bracket ? bracket(s, value, degree) : bracket(s, value)
                    next[degree + 1] = add_frame_coefficient(next[degree + 1], commutator_value)
                end
                value = next[degree + 1]
                value === nothing && continue
                divisor = depth + (connection ? 2 : 1)
                next[degree + 1] = normalize(divide_frame_coefficient(value, divisor, order), degree)
            end
            layer = next
        end
    end

    accumulate(A, 0, false)
    derivative === nothing || accumulate(derivative, 1, true)
    return Tuple(result)
end

function check_frame_variable(variable, name, relations)
    variable isa Symbolics.Num && !is_concrete_scalar(variable) &&
        SymbolicUtils.issym(Symbolics.value(variable)) && belongs(variable, RealField(), relations) ||
        throw(ArgumentError("$name must be a single real symbolic variable"))
end

frame_depends(value, variable) = any(child -> frame_depends(child, variable), expression_operands(value))
frame_depends(value::Tuple, variable) = any(child -> frame_depends(child, variable), value)
frame_depends(value::CanonicalExpr, variable) = frame_depends(value.arguments, variable)
frame_depends(value::Complex, variable) =
    frame_depends(real(value), variable) || frame_depends(imag(value), variable)
function frame_depends(value::Symbolics.Num, variable)
    function contains(raw)
        isequal(raw, Symbolics.value(variable)) && return true
        return SymbolicUtils.iscall(raw) && any(contains, SymbolicUtils.arguments(raw))
    end
    return contains(Symbolics.value(value))
end

function frame_leaf(value, order)
    coefficients = Any[nothing for _ in 0:order]
    coefficients[1] = value
    return coefficients
end

function frame_polynomial_product(left, right, order, remaining)
    result = Any[nothing for _ in 0:order]
    for n in 0:order, j in 0:n
        a, b = left[j + 1], right[n - j + 1]
        (a === nothing || b === nothing) && continue
        charge_frame_terms!(remaining, n, a, b)
        result[n + 1] = add_frame_coefficient(result[n + 1], a * b)
    end
    return result
end

function frame_polynomial_operation(method, args, convert, order, remaining)
    if method === (*)
        return foldl((left, right) -> frame_polynomial_product(left, right, order, remaining),
                     (convert(arg) for arg in args))
    elseif method === (+)
        return foldl((left, right) -> map(add_frame_coefficient, left, right),
                     (convert(arg) for arg in args))
    elseif method === (-) || method === adjoint
        if method === (-) && length(args) == 2
            return map(add_frame_coefficient, convert(first(args)),
                       map(c -> isnothing(c) ? nothing : -c, convert(last(args))))
        end
        return map(c -> isnothing(c) ? nothing : method(c), convert(only(args)))
    end
    throw(ArgumentError("frame inputs must be polynomials in the parameter with fixed operators"))
end

frame_reciprocal(value, relations) = guarded_divide(1, value, relations)
function frame_reciprocal(value::Union{Integer,Rational}, relations)
    iszero(value) && return guarded_divide(1, value, relations)
    return 1 // value
end

function frame_scalar_polynomial(value, parameter, order, remaining, relations)
    is_additive_zero(value) && return frame_leaf(nothing, order)
    frame_depends(value, parameter) || return frame_leaf(QExpr(value), order)
    if isequal(value, parameter)
        coefficients = frame_leaf(nothing, order)
        order >= 1 && (coefficients[2] = QExpr(1))
        return coefficients
    end
    convert(arg) = frame_scalar_polynomial(arg, parameter, order, remaining, relations)
    if value isa Complex
        return map(add_frame_coefficient, convert(real(value)),
                   map(c -> isnothing(c) ? nothing : im * c, convert(imag(value))))
    elseif value isa Symbolics.Num
        raw = Symbolics.value(value)
        if SymbolicUtils.iscall(raw)
            method = SymbolicUtils.operation(raw)
            args = map(Symbolics.wrap, SymbolicUtils.arguments(raw))
            if method === (^)
                base, exponent = args
                power = Symbolics.value(exponent)
                power isa Integer && power >= 0 ||
                    throw(ArgumentError("frame inputs must be polynomials in the parameter"))
                result = frame_leaf(QExpr(1), order)
                factor = convert(base)
                while power > 0
                    isodd(power) && (result = frame_polynomial_product(result, factor, order, remaining))
                    power >>= 1
                    power > 0 && (factor = frame_polynomial_product(factor, factor, order, remaining))
                end
                return result
            elseif method === (/)
                numerator, denominator = args
                if !frame_depends(denominator, parameter)
                    reciprocal = QExpr(frame_reciprocal(denominator, relations))
                    return map(c -> isnothing(c) ? nothing : reciprocal * c, convert(numerator))
                end
            end
            return frame_polynomial_operation(method, args, convert, order, remaining)
        end
    elseif value isa ScalarQuotient
        numerator, denominator = value.arguments
        if !frame_depends(denominator, parameter)
            reciprocal = QExpr(frame_reciprocal(denominator, relations))
            return map(c -> isnothing(c) ? nothing : reciprocal * c, convert(numerator))
        end
    end
    throw(ArgumentError("frame inputs must be polynomials in the parameter"))
end

function frame_polynomial(expr::CanonicalExpr, parameter, order;
                          relations=Relations(), max_terms=4096)
    check_frame_order(order, max_terms)
    check_frame_variable(parameter, "parameter", relations)
    remaining = Ref(max_terms)
    function extract(value)
        frame_depends(value, parameter) || return frame_leaf(value, order)
        if value.method === identity
            return frame_scalar_polynomial(only(value.arguments), parameter, order, remaining, relations)
        end
        return frame_polynomial_operation(value.method, value.arguments, extract, order, remaining)
    end
    coefficients = extract(expr)
    support = quantum_endpoint_data(expr)
    for (index, coefficient) in enumerate(coefficients)
        coefficient === nothing && continue
        charge_frame_terms!(remaining, index - 1, coefficient)
        lifted = same_joint_endpoints(expr, coefficient) ?
                 coefficient : expand_sum_branch(coefficient, support, relations)
        coefficients[index] = retain_joint_scope(lifted, expr.algebra)
    end
    return Tuple(coefficients)
end

function frame_reconstruct(coefficients, parameter, template; relations=Relations())
    result = nothing
    for (index, coefficient) in enumerate(coefficients)
        coefficient === nothing && continue
        degree = index - 1
        term = degree == 0 ? coefficient : parameter^degree * coefficient
        result = add_frame_coefficient(result, term)
    end
    result === nothing && return 0 * template
    if !same_joint_endpoints(result, template)
        result += 0 * template
    elseif !standard_frame_coefficient(template, relations)
        requirements = joint_domain_conditions(template, relations)
        if !isempty(requirements) && !issubset(requirements, joint_domain_conditions(result, relations))
            result += 0 * template
        end
    end
    return retain_joint_scope(result, template.algebra)
end

function frame_unresolved_derivative(value)
    raw = Symbolics.value(value)
    SymbolicUtils.iscall(raw) || return false
    SymbolicUtils.operation(raw) isa Symbolics.Differential && return true
    return any(frame_unresolved_derivative, SymbolicUtils.arguments(raw))
end

function frame_scalar_derivative(value, time)
    frame_depends(value, time) || return 0
    if value isa Complex
        return complex(frame_scalar_derivative(real(value), time),
                       frame_scalar_derivative(imag(value), time))
    elseif value isa Symbolics.Num
        derivative = Symbolics.expand_derivatives(Symbolics.Differential(time)(value))
        !frame_unresolved_derivative(derivative) && return derivative
    end
    throw(ArgumentError("unsupported scalar time dependence in the generator; supply derivative explicitly"))
end

function frame_derivative(expr::CanonicalExpr, time, relations=Relations(); max_terms=4096, degree=0)
    return differentiate_frame_operator(expr, time, relations, Ref(max_terms), degree)
end

function differentiate_frame_operator(expr, time, relations, remaining, degree)
    frame_depends(expr, time) || return 0 * expr
    method = expr.method
    args = expr.arguments
    result = if method === identity
        QExpr(frame_scalar_derivative(only(args), time))
    elseif method === (*)
        terms = map(filter(j -> frame_depends(args[j], time), eachindex(args))) do j
            differentiated = differentiate_frame_operator(args[j], time, relations, remaining, degree)
            factors = Base.setindex(args, differentiated, j)
            charge_frame_terms!(remaining, degree, factors...)
            return foldl(*, factors)
        end
        foldl(+, terms)
    elseif method in ((+), (-), adjoint)
        quantum_rebuild(method, map(arg -> differentiate_frame_operator(arg, time, relations, remaining, degree), args))
    else
        throw(ArgumentError("unsupported time dependence in the generator; supply derivative explicitly"))
    end
    return retain_joint_scope(result, expr.algebra)
end
