struct QuantumEquation
    expr::CanonicalExpr
    terms_per_line::Int
    max_width::Int
    label::Union{Nothing,Symbol,String}
end

function equation_limit(name, value)
    value isa Integer && !(value isa Bool) && 0 < value <= typemax(Int) ||
        throw(ArgumentError("$name must be a positive integer"))
    return Int(value)
end

"""
    equation(expr; terms_per_line=nothing, max_width=nothing, label=nothing)

Format a canonical quantum expression for notebook display. Only top-level
summands can start a new row. By default, rows fit roughly 80 mathematical
characters. Set `terms_per_line` for a fixed number of terms, or pass both
limits to break at whichever comes first.

Use `equation(H; label=:H, terms_per_line=2)` to label an operator with a
hatted H. A string label is always literal. The expression is unchanged.
"""
function equation(expr::CanonicalExpr; terms_per_line=nothing, max_width=nothing, label=nothing)
    if label !== nothing
        label isa Union{Symbol,AbstractString} && !isempty(strip(string(label))) ||
            throw(ArgumentError("label must be a nonempty symbol or string"))
        label isa AbstractString && (label = String(label))
    end
    count = isnothing(terms_per_line) ? typemax(Int) : equation_limit(:terms_per_line, terms_per_line)
    width = isnothing(max_width) ? (isnothing(terms_per_line) ? 80 : typemax(Int)) :
            equation_limit(:max_width, max_width)
    return QuantumEquation(expr, count, width, label)
end

function Base.show(io::IO, eq::QuantumEquation)
    eq.label === nothing || print(io, eq.label, " = ")
    show(io, eq.expr)
end

function equation_latex_label(eq)
    label = eq.label
    label === nothing && return ""
    label isa String && return raw"\mathrm{" * latex_text(label) * "}"
    return first(quantum_coverage_operand(eq.expr)) === :operator ?
        latex_operator_label(label) : latex_label(label)
end

# Estimate visible glyphs, ignoring style commands, TeX grouping and scripts'
# markup. This is a soft limit, since an indivisible term can exceed it.
function equation_width(latex)
    glyphs = replace(latex, r"\\(?:left|right|hat|mathrm|mathtt|text|texttt|frac)\b" => "",
                     r"\\[a-zA-Z]+|\\." => "x", r"[\s{}_^]" => "", r"[+-]" => " + ")
    return textwidth(glyphs)
end

function equation_breaks(eq, label, factor, parts)
    breaks = falses(length(parts))
    indent = isempty(label) ? 0 : equation_width(label) + 3
    width = indent + equation_width(factor)
    start = 1
    for (i, part) in pairs(parts)
        size = eq.max_width == typemax(Int) ? 0 : equation_width(part)
        if i > start && (i - start == eq.terms_per_line || width + size > eq.max_width)
            breaks[i] = true
            start = i
            width = indent + 2
        end
        width += size
    end
    return breaks
end

function scalar_summand_latex(term, index)
    value = Symbolics.Num(term)
    negative = latex_scalar_negative(value)
    sign = quantum_summand_sign(index, negative)
    return sign * sprint(show_latex_atom, negative ? latex_magnitude(value) : value)
end

function show_equation_body(io, eq, label)
    expr = eq.expr
    context = quantum_latex_context(expr)
    factor = ""
    if expr.method === (+) && all(term -> term isa CanonicalExpr, expr.arguments)
        coefficient, operands = quantum_sum_parts(expr.arguments)
        coefficient === nothing || (factor = sprint(show_latex_factor, coefficient) * raw"\,")
        parts = [sprint(show_quantum_summand, term, i, context) for (i, term) in pairs(operands)]
    elseif plain_symbolic_sum(expr) &&
           TermInterface.operation(Symbolics.value(only(expr.arguments))) === (+)
        # Use Symbolics' display order only for a literal scalar sum wrapped in QExpr.
        operands = TermInterface.sorted_arguments(Symbolics.value(only(expr.arguments)))
        parts = [scalar_summand_latex(term, i) for (i, term) in pairs(operands)]
    else
        isempty(label) || print(io, label, " = ")
        return show_quantum_latex(io, expr, context)
    end

    breaks = equation_breaks(eq, label, factor, parts)
    if !any(breaks)
        isempty(label) || print(io, label, " = ")
        expr.method === identity && return show_quantum_latex(io, expr, context)
        print(io, factor, raw"\left(")
        join(io, parts)
        print(io, raw"\right)")
        return
    end

    print(io, raw"\begin{aligned}", isempty(label) ? "& " : label * " &= ")
    # Fixed delimiters can span aligned rows without unbalanced \left/\right.
    isempty(factor) || print(io, factor, raw"\bigl(")
    for (index, part) in pairs(parts)
        if breaks[index]
            print(io, raw" \\ &\quad {}", lstrip(part))
        else
            print(io, part)
        end
    end
    isempty(factor) || print(io, raw"\bigr)")
    print(io, raw"\end{aligned}")
end

function Base.show(io::IO, ::MIME"text/latex", eq::QuantumEquation)
    print(io, raw"$$")
    show_equation_body(io, eq, equation_latex_label(eq))
    print(io, raw"$$")
end

Base.show(io::IO, mime::MIME"text/latex", expr::CanonicalExpr) = show(io, mime, equation(expr))
