import Latexify

function show_latex_atom(io::IO, value)
    print(io, raw"\texttt{", latex_text(value), '}')
end

show_latex_atom(io::IO, value::Point) = show_latex_point(io, value.method, value)
show_latex_point(io, method, value) = print(io, raw"\texttt{", latex_text(value), '}')

function Base.show(io::IO, ::MIME"text/latex", value::Point)
    print(io, raw"$$")
    show_latex_atom(io, value)
    print(io, raw"$$")
end

show_latex_atom(io::IO, value::Integer) = print(io, value)
show_latex_atom(io::IO, value::Bool) = print(io, Int(value))

function show_latex_atom(io::IO, value::Rational)
    show_latex_fraction(io, value, "")
end

function show_latex_fraction(io, value, suffix)
    n, d = numerator(value), denominator(value)
    if isone(d)
        (isempty(suffix) || !isone(n)) && print(io, n)
        print(io, suffix)
    else
        n < 0 && print(io, '-')
        magnitude = latex_magnitude(n)
        print(io, raw"\frac{")
        (isempty(suffix) || !isone(magnitude)) && print(io, magnitude)
        print(io, suffix, "}{", d, '}')
    end
end

function show_latex_atom(io::IO, value::AbstractFloat)
    if isnan(value)
        print(io, raw"\mathrm{NaN}")
    elseif isinf(value)
        signbit(value) && print(io, '-')
        print(io, raw"\infty")
    elseif iszero(value)
        print(io, '0')
    else
        parts = split(string(value), r"[eEfF]"; limit=2)
        if length(parts) == 1
            print(io, only(parts))
        else
            mantissa, exponent = parts
            exponent = startswith(exponent, '+') ? SubString(exponent, 2) : exponent
            print(io, mantissa, raw"\times 10^{", exponent, '}')
        end
    end
end

const LatexRealScalar = Union{Integer,Rational,AbstractFloat}
const LatexComplexScalar = Complex{<:LatexRealScalar}

latex_magnitude(value::Union{Integer,Rational}) = value < 0 ? abs(big(value)) : value
latex_magnitude(value::AbstractFloat) = abs(value)
latex_magnitude(value::LatexComplexScalar) = iszero(imag(value)) ?
    latex_magnitude(real(value)) : complex(0, latex_magnitude(imag(value)))

function show_latex_imaginary(io, value)
    unit = raw"\mathrm{i}"
    if value isa Rational
        show_latex_fraction(io, value, unit)
    else
        isone(value) || show_latex_atom(io, value)
        print(io, unit)
    end
end

function show_latex_atom(io::IO, value::LatexComplexScalar)
    a, b = reim(value)
    if iszero(b)
        show_latex_atom(io, a)
        return
    end
    if !iszero(a)
        show_latex_atom(io, a)
        print(io, b < 0 ? " - " : " + ")
    elseif b < 0
        print(io, '-')
    end
    show_latex_imaginary(io, latex_magnitude(b))
end

# KaTeX counts each ~ (Latexify's default product space) as a macro expansion and refuses more than 1000.
show_latex_atom(io::IO, value::Symbolics.Num) =
    print(io, Latexify.latexify(value; env=:raw, mult_symbol="\\ "))

latex_symbolic_negative(value::Symbolics.Num) = latex_symbolic_negative(scalar_raw(value))

function latex_symbolic_negative(term)
    term isa LatexRealScalar && return term < 0
    TermInterface.iscall(term) || return false
    arguments = TermInterface.arguments(term)
    operation = TermInterface.operation(term)
    operation === (-) && length(arguments) == 1 && return true
    operation === (/) && length(arguments) == 2 &&
        return latex_numerator_negative(first(arguments))
    operation === (*) || return false
    return isodd(count(arguments) do argument
        literal = scalar_raw(argument)
        literal isa LatexRealScalar && literal < 0
    end)
end

function latex_numerator_negative(value)
    term = scalar_raw(value)
    if TermInterface.iscall(term) && TermInterface.operation(term) === (+)
        return all(latex_numerator_negative, TermInterface.arguments(term))
    end
    return latex_symbolic_negative(term)
end

function latex_positive_numerator(value)
    term = scalar_raw(value)
    if TermInterface.iscall(term) && TermInterface.operation(term) === (+)
        # Retain the written term order and exact powers for the display.
        arguments = map(latex_positive_numerator, TermInterface.arguments(term))
        return SymbolicUtils.term(+, arguments...; type=Real)
    end
    return scalar_raw(-Symbolics.Num(term))
end

function show_latex_atom(io::IO, value::Complex{Symbolics.Num})
    a, b = reim(value)
    literal_a, literal_b = Symbolics.value(a), Symbolics.value(b)
    if literal_a isa LatexRealScalar && literal_b isa LatexRealScalar
        return show_latex_atom(io, complex(literal_a, literal_b))
    end
    iszero(b) && return show_latex_atom(io, a)
    negative = latex_symbolic_negative(b)
    if !iszero(a)
        show_latex_atom(io, a)
        print(io, negative ? " - " : " + ")
    elseif negative
        print(io, '-')
    end
    magnitude = negative ? latex_magnitude(b) : b
    literal = Symbolics.value(magnitude)
    if literal isa LatexRealScalar
        show_latex_imaginary(io, literal)
    else
        print(io, raw"\mathrm{i}")
        show_latex_factor(io, magnitude)
    end
end

latex_scalar_sum(value) = false
latex_scalar_sum(value::LatexComplexScalar) = !iszero(real(value)) && !iszero(imag(value))
latex_scalar_sum(value::Complex{Symbolics.Num}) = iszero(imag(value)) ?
    latex_scalar_sum(real(value)) : !iszero(real(value))

function latex_scalar_sum(value::Symbolics.Num)
    term = Symbolics.value(value)
    return TermInterface.iscall(term) && TermInterface.operation(term) in ((+), (-)) &&
           length(TermInterface.arguments(term)) > 1
end

latex_scalar_negative(value) = false
latex_scalar_negative(value::LatexRealScalar) = value < 0
latex_scalar_negative(value::Symbolics.Num) = latex_symbolic_negative(value)
latex_scalar_negative(value::LatexComplexScalar) =
    iszero(real(value)) ? imag(value) < 0 : iszero(imag(value)) && real(value) < 0
latex_scalar_negative(value::Complex{Symbolics.Num}) = iszero(real(value)) ?
    latex_symbolic_negative(imag(value)) : iszero(imag(value)) && latex_symbolic_negative(real(value))

function latex_magnitude(value::Symbolics.Num)
    latex_scalar_negative(value) || return value
    term = scalar_raw(value)
    if TermInterface.iscall(term) && TermInterface.operation(term) === (/)
        numerator, denominator = TermInterface.arguments(term)
        positive = latex_positive_numerator(numerator)
        return Symbolics.Num(SymbolicUtils.term(/, positive, denominator; type=Real))
    end
    return -value
end

latex_magnitude(value::Complex{Symbolics.Num}) = latex_scalar_negative(value) ? -value : value

function show_latex_factor(io, value; leading=true)
    grouped = latex_scalar_sum(value) || (!leading && latex_scalar_negative(value))
    grouped && print(io, raw"\left(")
    show_latex_atom(io, value)
    grouped && print(io, raw"\right)")
end
