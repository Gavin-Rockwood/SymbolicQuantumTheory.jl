function quantum_latex_unsigned(operand)
    negative = false
    while operand.method === (-)
        length(operand.arguments) == 1 && only(operand.arguments) isa CanonicalExpr || return nothing
        operand = only(operand.arguments)
        negative = !negative
    end
    return (; operand, negative)
end

function quantum_sum_weight(operand)
    signed = quantum_latex_unsigned(operand)
    signed === nothing && return nothing
    operand, negative = signed
    operands = operand.arguments
    operand.method === (*) && length(operands) > 1 &&
        all(factor -> factor isa CanonicalExpr, operands) || return nothing
    position = findfirst(quantum_literal_scalar, operands)
    position === nothing && return nothing
    factors = (operands[1:position-1]..., operands[position+1:end]...)
    if any(factor -> factor.method === (-), factors)
        signed_factors = map(quantum_latex_unsigned, factors)
        any(isnothing, signed_factors) && return nothing
        factors = map(part -> part.operand, signed_factors)
        negative = xor(negative, isodd(count(part -> part.negative, signed_factors)))
    end
    any(quantum_literal_scalar, factors) && return nothing
    scalar = only(operands[position].arguments)
    scalar isa Union{LatexRealScalar,LatexComplexScalar,Symbolics.Num,Complex{Symbolics.Num}} || return nothing
    scalar isa Union{LatexRealScalar,LatexComplexScalar} && !isfinite(scalar) && return nothing
    if scalar isa Symbolics.Num
        sign = latex_symbolic_negative(scalar)
        coefficient = sign ? -scalar : scalar
    else
        sign = latex_scalar_negative(scalar)
        coefficient = sign ? latex_magnitude(scalar) : scalar
    end
    return (; coefficient, factors, negative=xor(negative, sign))
end

function show_factored_quantum_sum(io, operands, context; positive=false)
    length(operands) > 1 || return false
    reference = quantum_sum_weight(first(operands))
    reference === nothing && return false
    coefficient = reference.coefficient
    isequal(coefficient, 1) && return false
    terms = map(quantum_sum_weight, Base.tail(operands))
    all(term -> term !== nothing && isequal(term.coefficient, coefficient), terms) || return false

    show_latex_factor(io, coefficient)
    print(io, raw"\,\left(")
    for (index, term) in enumerate((reference, terms...))
        print(io, index == 1 ? (term.negative ? "-" : "") : (term.negative ? " - " : " + "))
        show_quantum_product(io, term.factors, context)
    end
    print(io, raw"\right)")
    return true
end
