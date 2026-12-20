import Latexify

function latex_text(value)
    return replace(string(value),
                   '\\' => raw"\textbackslash{}", '{' => raw"\{", '}' => raw"\}",
                   '$' => raw"\$", '&' => raw"\&", '#' => raw"\#", '%' => raw"\%",
                   '_' => raw"\_", '^' => raw"\textasciicircum{}",
                   '~' => raw"\textasciitilde{}", '\n' => ' ', '\r' => ' ')
end

function latex_label(name::Symbol)
    name === :↑ && return raw"\uparrow"
    name === :↓ && return raw"\downarrow"
    name === :J₊ && return raw"\mathrm{J}_{+}"
    name === :J₋ && return raw"\mathrm{J}_{-}"
    return raw"\mathrm{" * latex_text(name) * "}"
end

function latex_label(indices::Tuple)
    return sprint() do io
        print(io, '{')
        for (position, index) in pairs(indices)
            position == 1 || print(io, ',')
            if index isa Symbol
                print(io, latex_label(index))
            else
                show_latex_atom(io, index)
            end
        end
        print(io, '}')
    end
end

function show_dirac(io::IO, name, kind)
    label = latex_label(name)
    if kind === :ket
        print(io, raw"\lvert", label, raw"\rangle")
    elseif kind === :bra
        print(io, raw"\langle", label, raw"\rvert")
    else
        print(io, label)
    end
end

function named_quantum_atom(expr::CanonicalExpr)
    expr.method === identity && length(expr.arguments) == 1 || return nothing
    atom = only(expr.arguments)
    atom isa Map && atom.method === identity && length(atom.arguments) == 1 || return nothing
    name = only(atom.arguments)
    role = canonical_role(atom.space)
    return name isa Symbol || (role isa KetRole && name isa Tuple) ? (name, role) : nothing
end

function show_latex_atom(io::IO, value)
    print(io, raw"\texttt{", latex_text(value), '}')
end

show_latex_atom(io::IO, value::Integer) = print(io, value)

function show_latex_atom(io::IO, value::Rational)
    print(io, raw"\frac{", numerator(value), "}{", denominator(value), '}')
end

show_latex_atom(io::IO, value::Symbolics.Num) = print(io, Latexify.latexify(value; env=:raw))

dirac_kind(::KetRole) = :ket
dirac_kind(::BraRole) = :bra
dirac_kind(role) = :ordinary

function dirac_atom(expr::CanonicalExpr)
    named = named_quantum_atom(expr)
    named === nothing || return named[1], dirac_kind(named[2])
    expr.method === adjoint && length(expr.arguments) == 1 || return nothing
    operand = only(expr.arguments)
    operand isa CanonicalExpr || return nothing
    named = named_quantum_atom(operand)
    named === nothing && return nothing
    kind = dirac_kind(named[2])
    kind === :ket && return named[1], :bra
    kind === :bra && return named[1], :ket
    return nothing
end

function show_quantum_product(io::IO, operands)
    position = 1
    while position <= length(operands)
        position == 1 || print(io, raw"\,")
        left = dirac_atom(operands[position])
        right = position < length(operands) ? dirac_atom(operands[position + 1]) : nothing
        if left !== nothing && left[2] === :bra && right !== nothing && right[2] === :ket
            print(io, raw"\langle", latex_label(left[1]), raw"\mid", latex_label(right[1]), raw"\rangle")
            position += 2
        else
            show_quantum_latex(io, operands[position])
            position += 1
        end
    end
end

function show_quantum_latex(io::IO, expr::CanonicalExpr)
    atom = dirac_atom(expr)
    if atom !== nothing
        show_dirac(io, atom...)
    elseif expr.method === identity && length(expr.arguments) == 1
        show_latex_atom(io, only(expr.arguments))
    elseif expr.method === adjoint && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        print(io, raw"\left(")
        show_quantum_latex(io, only(expr.arguments))
        print(io, raw"\right)^{\dagger}")
    elseif expr.method in (+, *) && all(value -> value isa CanonicalExpr, expr.arguments)
        if expr.method === (*)
            show_quantum_product(io, expr.arguments)
        else
            print(io, raw"\left(")
            for (index, operand) in pairs(expr.arguments)
                index == 1 || print(io, " + ")
                show_quantum_latex(io, operand)
            end
            print(io, raw"\right)")
        end
    elseif expr.method === (-) && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        print(io, '-')
        show_quantum_latex(io, only(expr.arguments))
    else
        show_latex_atom(io, expr)
    end
end

function Base.show(io::IO, ::MIME"text/latex", expr::CanonicalExpr)
    print(io, '$')
    show_quantum_latex(io, expr)
    print(io, '$')
end
