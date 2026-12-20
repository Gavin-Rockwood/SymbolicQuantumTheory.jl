# These hooks dispatch on our function heads, leaving Symbolics' scalar printers intact.
const QuantumScalarOperation = Union{typeof(qoverlap),typeof(qtrace),typeof(qscalar),DeltaOperation,typeof(qbound),typeof(qfactorial),typeof(qchartintegral)}

upright_scalar_name(f) = nothing
upright_scalar_name(::typeof(SpecialFunctions.digamma)) = "digamma"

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

# Only reassemble a sum when every real overlap projection has exactly the
# corresponding imaginary projection. An explicitly real/imaginary term, a
# complex offset, or a mixed expression keeps its native scalar display.
function math_overlap_sum(x)
    x isa Complex{<:Symbolics.Num} || return nothing
    terms(v)=begin
        u=SymbolicUtils.unwrap(v)
        TI.iscall(u) && TI.operation(u)===(+) ? TI.arguments(u) : (u,)
    end
    real_terms,imag_terms=terms(real(x)),terms(imag(x))
    length(real_terms)>1 || return nothing
    pending=collect(imag_terms); out=Any[]
    for term in real_terms
        if SymbolicUtils.isconst(term)
            v=SymbolicUtils.unwrap_const(term)
            v isa Real || return nothing
            push!(out,v)
            continue
        end
        TI.iscall(term) && TI.operation(term)===real || return nothing
        call=only(TI.arguments(term))
        is_overlap_call(call) || return nothing
        expected=imag(call)
        match=findfirst(v->isequal(v,expected),pending)
        match===nothing && return nothing
        deleteat!(pending,match)
        push!(out,Tuple(display_operand.(TI.arguments(call))))
    end
    isempty(pending) ? Tuple(out) : nothing
end

# A complete rectangular unit phase has the same real angle in cos and sin.
# Recognize it for display only, keeping native symbolic scalar arithmetic.
function math_phase_angle(x)
    x isa Complex{<:Symbolics.Num} || return nothing
    r,j = SymbolicUtils.unwrap(real(x)),SymbolicUtils.unwrap(imag(x))
    r isa SymbolicUtils.BasicSymbolic && TI.iscall(r) && TI.operation(r)===cos || return nothing
    j isa SymbolicUtils.BasicSymbolic && TI.iscall(j) && TI.operation(j)===sin || return nothing
    angle=only(TI.arguments(r))
    isequal(angle,only(TI.arguments(j))) ? display_operand(angle) : nothing
end

function math_overlap(a,b,latex;context=IOContext(devnull),collapsed=false)
    context=math_context(context,a,b)
    atomic(k)=k.atom!==nothing && k.atom.kind in (:ket,:eigenket)
    label(k)=atomic(k) ? math_state_label(k,latex;context) : math_fence(math_leaf(k,latex;context),latex)
    l,r=label(a),label(b)
    if collapsed
        if math_explicit(context) || math_space_labels(context)
            atomic(a) && (l*=math_state_qualifier(a,latex;context))
            atomic(b) && (r*=math_state_qualifier(b,latex;context))
        end
        return (latex ? "\\mathbb{O}\\left(" : "𝕆(") * l *
            (latex ? " \\middle| " : " | ") * r * (latex ? "\\right)" : ")")
    end
    lq=atomic(a) ? math_state_qualifier(a,latex;context) : ""
    rq=atomic(b) ? math_state_qualifier(b,latex;context) : ""
    prefix=latex && !isempty(lq) ? "{}"*lq : lq
    prefix*(latex ? "\\left\\langle "*l*" \\middle| "*r*" \\right\\rangle" : "⟨"*l*"|"*r*"⟩")*rq
end

function math_scalar_call(f, args, latex; context=IOContext(devnull))
    values = map(display_operand, args)
    context = math_context(context, values...)
    leaf(x) = math_leaf(x, latex; context)
    fence(x) = math_fence(leaf(x), latex)
    name = upright_scalar_name(f)
    name === nothing || return (latex ? "\\operatorname{" * name * "}" : name) * fence(only(values))
    if f === exp
        return latex ? "e^{"*leaf(only(values))*"}" : "exp"*fence(only(values))
    elseif f === qoverlap
        return math_overlap(values...,latex;context,collapsed=true)
    elseif f === qtrace
        return (latex ? "\\operatorname{tr}" : "tr") * fence(only(values))
    elseif f === qscalar
        return (latex ? "\\operatorname{scalar}" : "scalar") * fence(only(values))
    elseif f isa DeltaOperation
        return math_delta(f,values,latex,leaf,fence)
    elseif f === qbound
        return math_bound(values..., latex; context)
    elseif f === qchartintegral
        spec,density,body=values
        patch=leaf(spec.carrier.chart.name)
        q=join(map(i->leaf(indexvalue(i)),spec.indices),latex ? "\\," : " ")
        return latex ? "\\int_{"*patch*"} "*fence(body)*fence(density)*"\\,d("*q*")" :
            "∫["*patch*"] "*fence(body)*fence(density)*" d("*q*")"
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

# Attach context only to temporary scalar display trees. Let Symbolics format
# arithmetic, but preserve the enclosing display options and upright names.
struct QuantumDisplayContext end

function math_scalar_tree(x, context, scoped)
    x isa SymbolicUtils.BasicSymbolic && TI.iscall(x) || return x
    head = TI.operation(x)
    if head===exp || upright_scalar_name(head) !== nothing || (scoped && head isa QuantumScalarOperation)
        return SymbolicUtils.setmetadata(x, QuantumDisplayContext, context)
    end
    head isa QuantumScalarOperation && return x
    original = TI.arguments(x)
    args = map(a -> math_scalar_tree(a, context, scoped), original)
    all(a === b for (a,b) in zip(args,original)) && return x
    return TI.maketerm(typeof(x), head, args, TI.metadata(x))
end

function math_scalar_view(x, context)
    if x isa Complex
        r,j = real(x),imag(x)
        re,im_part = math_scalar_view(r,context),math_scalar_view(j,context)
        return re === r && im_part === j ? x : complex(re,im_part)
    end
    raw = SymbolicUtils.unwrap(x)
    raw isa SymbolicUtils.BasicSymbolic || return x
    result = math_scalar_tree(raw,context,math_space_labels(context) || math_explicit(context))
    return result === raw ? x : Symbolics.wrap(result)
end

function Symbolics._toexpr_metadata(x, ::Type{QuantumDisplayContext}, context; kwargs...)
    return LaTeXStrings.LaTeXString(math_scalar_call(TI.operation(x), TI.arguments(x), true; context))
end
