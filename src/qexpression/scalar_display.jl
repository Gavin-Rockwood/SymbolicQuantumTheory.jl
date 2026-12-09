# These hooks dispatch on our function heads, leaving Symbolics' scalar printers intact.
const QuantumScalarOperation = Union{typeof(qoverlap),typeof(qtrace),typeof(qdelta),typeof(qbound),typeof(qfactorial)}

function display_operand(x)
    value = SymbolicUtils.unwrap(x)
    return value isa SymbolicUtils.BasicSymbolic && SymbolicUtils.isconst(value) ?
        SymbolicUtils.unwrap_const(value) : Symbolics.wrap(value)
end

# Symbolics unwraps real(z)+im*imag(z) back to z, but not its conjugate.
# Recognize only a complete, bare overlap (or its conjugate) for presentation;
# explicit real/imag calls and unrelated complex scalars keep native printing.
function math_overlap_operands(x)
    x isa Complex{<:Symbolics.Num} || return nothing
    re = SymbolicUtils.unwrap(real(x))
    re isa SymbolicUtils.BasicSymbolic && TI.iscall(re) && TI.operation(re) === real || return nothing
    call = only(TI.arguments(re))
    call isa SymbolicUtils.BasicSymbolic && TI.iscall(call) && TI.operation(call) === qoverlap || return nothing
    im_part = SymbolicUtils.unwrap(imag(x))
    expected = imag(call)
    args = TI.arguments(call)
    isequal(im_part,expected) && return args
    isequal(im_part,-expected) && return reverse(args)
    nothing
end

function math_scalar_call(f, args, latex; context=IOContext(devnull))
    values = map(display_operand, args)
    context = math_context(context, values...)
    leaf(x) = math_leaf(x, latex; context)
    fence(x) = math_fence(leaf(x), latex)
    if f === qoverlap
        a, b = values
        if a.atom !== nothing && b.atom !== nothing &&
           a.atom.kind in (:ket, :eigenket) && b.atom.kind in (:ket, :eigenket)
            left = math_state_label(a, latex; context)
            right = math_state_label(b, latex; context)
            left_qualifier = math_state_qualifier(a, latex; context)
            right_qualifier = math_state_qualifier(b, latex; context)
            prefix = latex && !isempty(left_qualifier) ? "{}" * left_qualifier : left_qualifier
            bracket = latex ? "\\left\\langle " * left * " \\middle| " * right * " \\right\\rangle" :
                "⟨" * left * "|" * right * "⟩"
            return prefix * bracket * right_qualifier
        end
        return fence(a) * (latex ? "^{\\dagger}\\," : "† * ") * fence(b)
    elseif f === qtrace
        return (latex ? "\\operatorname{tr}" : "tr") * fence(only(values))
    elseif f === qdelta
        measure, a, b = values
        if measure isa CountingMeasure
            return latex ? "\\delta_{" * leaf(a) * "," * leaf(b) * "}" : "δ[" * leaf(a) * ", " * leaf(b) * "]"
        end
        return (latex ? "\\delta" : "δ") * math_fence(leaf(a) * " - " * leaf(b), latex)
    elseif f === qbound
        return math_bound(values..., latex; context)
    end
    return fence(only(values)) * "!"
end

function SymbolicUtils.show_call(io::IO, f::QuantumScalarOperation, x::SymbolicUtils.BasicSymbolic{T}; kwargs...) where {T}
    print(io, math_scalar_call(f, TI.arguments(x), false; context=io))
end

function Symbolics._toexpr_op(f::QuantumScalarOperation, args; kwargs...)
    return LaTeXStrings.LaTeXString(math_scalar_call(f, args, true))
end

function SymbolicUtils.show_metadata(io::IO, x::SymbolicUtils.BasicSymbolic, ::Type{IndexDisplayName}, name)
    print(io, name)
    return true
end

function Symbolics._toexpr_metadata(x, ::Type{IndexDisplayName}, name; kwargs...)
    return LaTeXStrings.LaTeXString(math_leaf(name, true))
end

function SymbolicUtils.show_metadata(io::IO, x::SymbolicUtils.BasicSymbolic, ::Type{ReducedPlanckDisplay}, value)
    print(io, "ℏ")
    return true
end

function Symbolics._toexpr_metadata(x, ::Type{ReducedPlanckDisplay}, value; kwargs...)
    return LaTeXStrings.LaTeXString(raw"\hbar")
end

# Attach context only to temporary scalar display trees. This lets Symbolics'
# own Latexify recipe format arithmetic while our embedded quantum calls retain
# the full enclosing expression's spaces and explicit-display preference.
struct QuantumDisplayContext end

function math_scalar_tree(x, context)
    x isa SymbolicUtils.BasicSymbolic && TI.iscall(x) || return x
    if TI.operation(x) isa QuantumScalarOperation
        return SymbolicUtils.setmetadata(x, QuantumDisplayContext, context)
    end
    args = map(a -> math_scalar_tree(a, context), TI.arguments(x))
    return TI.maketerm(typeof(x), TI.operation(x), args, TI.metadata(x))
end

function math_scalar_view(x, context)
    math_space_labels(context) || math_explicit(context) || return x
    if x isa Complex
        return complex(math_scalar_view(real(x), context), math_scalar_view(imag(x), context))
    end
    raw = SymbolicUtils.unwrap(x)
    return raw isa SymbolicUtils.BasicSymbolic ? Symbolics.wrap(math_scalar_tree(raw, context)) : x
end

function Symbolics._toexpr_metadata(x, ::Type{QuantumDisplayContext}, context; kwargs...)
    return LaTeXStrings.LaTeXString(math_scalar_call(TI.operation(x), TI.arguments(x), true; context))
end
