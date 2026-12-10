"""
    QuantumDisplay(value; space=nothing, explicit=false)

A presentation view of a quantum expression or scalar. Infer relevant spaces from
all surviving operands, or supply the full space as a space or tuple of spaces.
The supplied space must contain every space occurring in the expression.
`explicit=true` retains stored identity factors and tensor-product symbols.
This view neither embeds an operator in a larger space nor changes its signature.
"""
struct QuantumDisplay{T}
    value::T
    spaces::Tuple
    explicit::Bool
end

function QuantumDisplay(value::Union{QExpr,Number}; space=nothing, explicit=false)
    inferred = value isa QExpr && ismorphism(value) ? () : scope(value)
    spaces = space === nothing ? inferred : boundary(space)
    all(h -> h in spaces, inferred) ||
        throw(ArgumentError("display space must contain all spaces in the expression"))
    return QuantumDisplay(value, spaces, explicit)
end

function math_context(context, values...)
    get(context, :quantum_display_spaces, nothing) !== nothing && return context
    found = Set{AbstractSpace}()
    for value in values
        collectscope!(found, value)
    end
    return IOContext(context, :quantum_display_spaces=>boundary(found))
end

math_explicit(context) = get(context, :quantum_explicit_tensor, false)
math_space_labels(context) = !math_explicit(context) &&
    length(get(context, :quantum_display_spaces, ())) > 1

function math_view_context(io, view::QuantumDisplay)
    return IOContext(io, :quantum_display_spaces=>view.spaces,
        :quantum_explicit_tensor=>view.explicit)
end

# Only pure identity trees can disappear as independent operator factors. A sum,
# exponential, scalar multiple, zero, or an operator merely named I cannot.
function math_identity_tree(x::QExpr)
    x.op in (:identity, :globalidentity) && return true
    return x.op === :mul && all(math_identity_tree, x.args)
end

function Base.show(io::IO, view::QuantumDisplay)
    print(io, math_leaf(view.value, false; context=math_view_context(io, view)))
end
Base.show(io::IO, ::MIME"text/plain", view::QuantumDisplay) = show(io, view)
