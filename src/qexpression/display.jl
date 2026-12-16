# Rendering never simplifies or reconstructs quantum expressions. In particular,
# nested products retain their parentheses because grouping affects signatures.
math_fence(s, latex) = latex ? "\\left(" * s * "\\right)" : "(" * s * ")"

# Hats belong to operator symbols; scalars, states, and space labels keep their
# own notation. Apply the hat before generator subscripts and adjoint markers.
math_hat(label,latex)=latex ? "\\hat{"*label*"}" : label*"\u0302"

const OPERATOR_SCRIPT = r"(?<!\\)[_^]"

function math_named_operator(name::Symbol, label, latex)
    latex || return math_hat(label,false)
    # Work with Latexify's spelling of Greek and Unicode-scripted names, while
    # keeping the accent on the base. A TeX command such as \sigma is one glyph.
    script=findfirst(OPERATOR_SCRIPT,label)
    base,suffix=if script===nothing || first(script)==firstindex(label)
        label,""
    else
        i=first(script)
        label[firstindex(label):prevind(label,i)],label[i:end]
    end
    if occursin(r"^[_^][A-Za-z0-9]$",suffix)
        suffix=string(first(suffix),"{",last(suffix),"}")
    end
    command=length(replace(base,r"\\[A-Za-z]+|\\."=>"x"))>1 ? "\\widehat" : "\\hat"
    accented=command*"{"*base*"}"
    text_subscript=match(r"^[^_]+_([A-Za-z]{2,})$",string(name))
    if text_subscript!==nothing
        word=only(text_subscript.captures)
        subscript="_{"*word*"}"
        if endswith(suffix,subscript)
            preceding=chop(suffix;head=0,tail=length(subscript))
            accented*=preceding
            occursin(r"(?<!\\)_",preceding) && (accented=math_fence(accented,true))
            return accented*"_{\\mathrm{"*word*"}}"
        end
    end
    accented*suffix
end

function math_coefficient(c,latex;context=IOContext(devnull),aliases=Dict())
    leaf(v)=math_leaf(v,latex;context,aliases)
    if c isa Complex
        angle=math_phase_angle(c)
        if angle!==nothing
            phase=math_coefficient(angle,latex;context,aliases)
            return latex ? "e^{"*phase*"\\,i}" : "exp("*phase*" * im)"
        end
        if scalarzero(real(c))
            b=imag(c)
            scalarone(b) && return latex ? "i" : "im"
            isequal(b,-1) && return latex ? "-i" : "-im"
            # A symbolic coefficient can end in a control word such as \omega.
            suffix=latex ? (b isa Symbolics.Num ? "\\,i" : "i") : b isa Union{Integer,AbstractFloat} ? "im" : " * im"
            return math_coefficient(b,latex;context,aliases)*suffix
        end
        scalarzero(imag(c)) && return math_coefficient(real(c),latex;context,aliases)
        return math_fence(leaf(c),latex)
    end
    value=SymbolicUtils.unwrap(c)
    additive=value isa SymbolicUtils.BasicSymbolic && TI.iscall(value) &&
        (TI.operation(value)===(+) || (TI.operation(value)===(-) && length(TI.arguments(value))>1))
    additive ? math_fence(leaf(c),latex) : leaf(c)
end

function math_scaled(coefficient,body,latex;context=IOContext(devnull),aliases=Dict())
    islegacy_scalar(body) && body.op in (:identity,:globalidentity) &&
        return math_coefficient(coefficient,latex;context,aliases)
    rendered=math_leaf(body,latex;context,aliases)
    quantum=body.op in (:add,:bound) ? math_fence(rendered,latex) : rendered
    isequal(coefficient,-1) && return "-"*quantum
    math_coefficient(coefficient,latex;context,aliases)*(latex ? "\\," : " ")*quantum
end

function math_sum(terms, leaf)
    result = lstrip(leaf(first(terms)))
    for term in Base.tail(terms)
        rendered = lstrip(leaf(term))
        result *= startswith(rendered, "-") ? " - " * lstrip(chop(rendered; head=1, tail=0)) : " + " * rendered
    end
    result
end

function math_leaf(x, latex; context=IOContext(devnull), aliases=Dict())
    x isa QExpr && return math_expression(x, latex; context, aliases)
    x isa Index && return math_leaf(x.name, latex; context, aliases)
    if !isempty(aliases) && x isa Number
        x = substitute(x, aliases)
    end
    overlap_args = math_overlap_operands(x)
    overlap_args === nothing || return math_scalar_call(qoverlap, overlap_args, latex; context)
    overlap_sum = math_overlap_sum(x)
    overlap_sum === nothing || return math_sum(overlap_sum,t->t isa Tuple ? math_overlap(t...,latex;context,collapsed=true) : math_leaf(t,latex;context))
    if latex
        value = x isa Number ? math_scalar_view(x, context) : x
        return String(Latexify.latexify(value isa AbstractString ? Symbol(value) : value; env=:raw))
    end
    x isa Symbol && return string(x)
    return sprint(show, x; context)
end

function math_space(h, latex; context=IOContext(devnull))
    leaf(x) = math_leaf(x, latex; context)
    h isa Union{HilbertSpace,ContinuousSpace} && return leaf(h.name)
    h isa FiberSpace && return leaf(h.bundle.name) * (latex ? "_{" * leaf(h.site) * "}" : "[" * leaf(h.site) * "]")
    if h isa TensorSpace
        return join((math_space(f, latex; context) for f in h.factors), latex ? " \\otimes " : " ⊗ ")
    end
    h isa SectionSpace && return (latex ? "\\Gamma" : "Γ") * math_fence(leaf(h.bundle.name), latex)
    h isa FockSpace && return (latex ? "\\mathcal{F}" : "F") * math_fence(math_space(h.oneparticle, latex; context), latex)
    h isa SectorSpace && return math_space(h.parent, latex; context) * (latex ? "_{" * leaf(h.label) * "}" : "[" * leaf(h.label) * "]")
    return leaf(nameof(typeof(h)))
end

function math_operator_label(label, x, latex; context=IOContext(devnull))
    math_space_labels(context) && isoperator(x) || return label
    function spaces_label(spaces)
        function label_space(h)
            space_text = math_space(h, latex; context)
            if latex && h isa Union{HilbertSpace,ContinuousSpace} && length(string(h.name)) > 1
                return "\\mathrm{" * space_text * "}"
            end
            return space_text
        end
        return join(label_space.(spaces), latex ? " \\otimes " : " ⊗ ")
    end
    support = isendo(x) ? spaces_label(x.sig.left) :
        spaces_label(x.sig.right) * (latex ? " \\to " : " → ") * spaces_label(x.sig.left)
    # A bare TeX group can collapse to a scripted atom. A fence keeps its
    # intrinsic superscript separate from the outer support superscript.
    base = occursin('^', label) ? math_fence(label,true) : "{" * label * "}"
    return latex ? base * "^{(" * support * ")}" : label * "^(" * support * ")"
end

function math_state_label(x, latex; context=IOContext(devnull), aliases=Dict())
    atom = x.atom
    (atom.kind === :ket || atom.data.family.notation.show_name) && return math_leaf(atom.name, latex; context, aliases)
    label = join((math_leaf(v, latex; context, aliases) for v in atom.data.labels), ", ")
    if atom.data.degeneracy !== nothing
        label *= "; " * math_leaf(atom.data.degeneracy, latex; context, aliases)
    end
    return label
end

function math_state_qualifier(x, latex; context=IOContext(devnull))
    x.atom.kind === :eigenket || return ""
    notation = x.atom.data.family.notation
    notation.qualifier === nothing && return ""
    label = math_leaf(notation.qualifier, latex; context)
    if latex
        notation.roman && (label = "\\mathrm{" * label * "}")
        return "_{" * label * "}"
    end
    return "_" * label
end

function math_state(x, latex; bra=false, context=IOContext(devnull), aliases=Dict())
    label = math_state_label(x, latex; context, aliases)
    qualifier = math_state_qualifier(x, latex; context)
    if bra
        # Empty braces anchor a leading LaTeX subscript without attaching it to
        # the preceding expression when this bra is embedded in a product.
        prefix = latex && !isempty(qualifier) ? "{}" * qualifier : qualifier
        return prefix * (latex ? "\\left\\langle " * label * "\\right|" : "⟨" * label * "|")
    end
    return (latex ? "\\left|" * label * "\\right\\rangle" : "|" * label * "⟩") * qualifier
end

generator_notation(x,latex) = algebra(x.atom.data.space).generator_notation(x.atom.name,latex)
function scripted_generator(x,latex)
    isgen(x) || return false
    notation=generator_notation(x,latex)
    notation!==nothing && notation.scripted
end

function math_generator(x, latex; context=IOContext(devnull), aliases=Dict())
    notation=generator_notation(x,latex)
    label=notation===nothing ? math_named_operator(x.atom.name,math_leaf(x.atom.name,latex;context,aliases),latex) : notation.label
    if x.atom.data.label !== nothing
        mode = math_leaf(x.atom.data.label, latex; context, aliases)
        latex && occursin(r"(?<!\\)_",label) && (label=math_fence(label,true))
        label *= latex ? "_{" * mode * "}" : "[" * mode * "]"
    end
    return label
end

function math_bound(index, measure, body, latex; context=IOContext(devnull), aliases=Dict())
    local_aliases = copy(aliases)
    local_aliases[indexvalue(index)] = Symbolics.variable(index.name)
    label = math_leaf(index.name, latex; context, aliases)
    content = math_leaf(body, latex; context, aliases=local_aliases)
    if measure isa CountingMeasure
        values = join((math_leaf(v, latex; context, aliases) for v in measure.values), ", ")
        domain = latex ? "\\left\\{" * values * "\\right\\}" : "{" * values * "}"
        return latex ? "\\sum_{" * label * " \\in " * domain * "} " * math_fence(content, true) :
            "Σ[" * label * " ∈ " * domain * "] " * math_fence(content, false)
    end
    measure_name = math_leaf(measure.name, latex; context, aliases)
    return latex ? "\\int " * math_fence(content, true) * "\\,\\mathrm{d}\\mu_{" * measure_name * "}(" * label * ")" :
        "∫ " * math_fence(content, false) * " dμ[" * string(measure.name) * "](" * label * ")"
end

function math_expression(x::QExpr, latex; context=IOContext(devnull), aliases=Dict())
    ismorphism(x) && return morphism_text(x,latex;context,aliases)
    context = math_context(context, x)
    leaf(v) = math_leaf(v, latex; context, aliases)
    fence(v) = math_fence(leaf(v), latex)
    if x.atom !== nothing
        if x.atom.kind in (:ket, :eigenket)
            return math_state(x, latex; context, aliases)
        end
        label = x.atom.kind === :generator ? math_generator(x, latex; context, aliases) : math_named_operator(x.atom.name,leaf(x.atom.name),latex)
        return math_operator_label(label, x, latex; context)
    end
    x.op in (:globalidentity, :identity) && return islegacy_scalar(x) ? "1" : latex ? "\\mathbb{I}" : "𝕀"
    # Ordinary math omits typed-zero boundaries; the signature remains inspectable.
    x.op === :zero && return "0"
    a = x.args
    if x.op === :overlap
        return math_overlap(a...,latex;context)
    elseif x.op === :trace
        return (latex ? "\\operatorname{tr}" : "tr") * fence(only(a))
    elseif x.op === :occupation
        rendered=leaf(a[2])
        ns=occupation_tuple(a[1])
        replacements=map((c,n)->leaf(c)=>leaf(n),occupation_coordinates(ns),ns)
        if latex && math_space_labels(context)
            # The scalar renderer adds `^` before substituting the displayed
            # coordinates. Parenthesize only the bases receiving that power.
            powers=map(p->(p.first*"^")=>(math_fence(p.second,true)*"^"),replacements)
            rendered=replace(rendered,powers...,replacements...)
        else
            rendered=replace(rendered,replacements...)
        end
        return math_fence(rendered,latex)
    elseif x.op === :mul
        child(v) = v isa QExpr && v.op in (:add, :mul, :scale, :bound) ? fence(v) : leaf(v)
        independent = isempty(intersect((a[1].sig.left..., a[1].sig.right...), (a[2].sig.left..., a[2].sig.right...)))
        tensor_operators = independent && all(isoperator, a) && all(isendo, a)
        if tensor_operators && !math_explicit(context)
            left_identity, right_identity = map(math_identity_tree, a)
            left_identity && right_identity && return latex ? "\\mathbb{I}" : "𝕀"
            left_identity && return leaf(a[2])
            right_identity && return leaf(a[1])
        end
        explicit_tensor = independent && !any(islegacy_scalar,a) && (!tensor_operators || math_explicit(context))
        separator = explicit_tensor ? (latex ? " \\otimes " : " ⊗ ") : (latex ? " \\, " : " * ")
        result = child(a[1]) * separator * child(a[2])
        if isket(a[1]) && isbra(a[2]) && math_space_labels(context)
            return math_operator_label(math_fence(result, latex), x, latex; context)
        end
        return result
    elseif x.op === :scale
        return math_scaled(a[1],a[2],latex;context,aliases)
    elseif x.op === :add
        return math_sum(a,leaf)
    elseif x.op === :adjoint
        child = only(a)
        if child.atom !== nothing && child.atom.kind in (:ket, :eigenket)
            return math_state(child, latex; bra=true, context, aliases)
        end
        rendered=leaf(child)
        base = child.op === :atom && !math_space_labels(context) && !scripted_generator(child,latex) &&
            !(latex && occursin(r"(?<!\\)\^",rendered)) ? rendered : math_fence(rendered,latex)
        return base * (latex ? "^{\\dagger}" : "†")
    elseif x.op === :power
        rendered=leaf(a[1])
        base = a[1].op === :atom && !math_space_labels(context) && !scripted_generator(a[1],latex) &&
            !(latex && occursin(r"(?<!\\)\^",rendered)) ? rendered : math_fence(rendered,latex)
        return latex ? base * "^{" * leaf(a[2]) * "}" : base * "^" * string(a[2])
    elseif x.op === :exp
        return latex ? "e^{" * leaf(only(a)) * "}" : "exp" * fence(only(a))
    elseif x.op in (:sin,:cos)
        return (latex ? "\\" : "") * string(x.op) * fence(only(a))
    elseif x.op === :partialtrace
        factors = join((math_space(h, latex; context) for h in a[2]), ", ")
        return (latex ? "\\operatorname{tr}_{" * factors * "}" : "tr[" * factors * "]") * fence(a[1])
    elseif x.op in (:bound,:resolution)
        return math_bound(a[1:3]..., latex; context, aliases)
    end
    return leaf(x.op) * math_fence(join(leaf.(a), ", "), latex)
end

Base.show(io::IO, x::QExpr) = print(io, math_expression(x, false; context=io))
Base.show(io::IO, ::MIME"text/plain", x::QExpr) = show(io, x)
