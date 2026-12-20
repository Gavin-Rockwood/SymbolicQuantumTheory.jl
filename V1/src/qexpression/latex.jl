Latexify.@latexrecipe function f(x::QExpr)
    env --> :equation
    return LaTeXStrings.LaTeXString(math_expression(x, true))
end

function Base.show(io::IO, ::MIME"text/latex", x::QExpr)
    print(io, "\$\$ ", math_expression(x, true; context=io), " \$\$")
end

function Base.show(io::IO, ::MIME"text/latex", xs::AbstractArray{<:QExpr})
    print(io, "\$\$ ", Latexify.latexify(xs; env=:raw), " \$\$")
end

Latexify.@latexrecipe function f(view::QuantumDisplay)
    env --> :equation
    return LaTeXStrings.LaTeXString(math_leaf(view.value, true;
        context=math_view_context(IOContext(devnull), view)))
end

function Base.show(io::IO, ::MIME"text/latex", view::QuantumDisplay)
    print(io, "\$\$ ", math_leaf(view.value, true; context=math_view_context(io, view)), " \$\$")
end
