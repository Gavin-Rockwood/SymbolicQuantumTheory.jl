# Rendering never simplifies or reconstructs quantum expressions. In particular,
# nested products retain their parentheses because grouping affects signatures.
math_fence(s, latex) = latex ? "\\left(" * s * "\\right)" : "(" * s * ")"

function math_leaf(x, latex; context=IOContext(devnull), aliases=Dict())
    x isa QExpr && return math_expression(x, latex; context, aliases)
    x isa Index && return math_leaf(x.name, latex; context, aliases)
    if !isempty(aliases) && x isa Number
        x = Symbolics.substitute(x, aliases)
    end
    overlap_args = math_overlap_operands(x)
    overlap_args === nothing || return math_scalar_call(qoverlap, overlap_args, latex; context)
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
    # Braces prevent a second superscript on generators such as a† or J².
    return latex ? "{" * label * "}^{(" * support * ")}" : label * "^(" * support * ")"
end

function math_state_label(x, latex; context=IOContext(devnull), aliases=Dict())
    atom = x.atom
    atom.kind === :ket && return math_leaf(atom.name, latex; context, aliases)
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

function math_generator(x, latex; context=IOContext(devnull), aliases=Dict())
    name = x.atom.name
    product = algebra(x.atom.data.space).product_rule
    label = math_leaf(name, latex; context, aliases)
    if product === pauli_product && name in (:sx, :sy, :sz)
        axis = string(last(string(name)))
        label = latex ? "\\sigma_{" * axis * "}" : "σ" * axis
    elseif product in (boson_product, canonical_product) && name === :adag
        label = latex ? "a^{\\dagger}" : "a†"
    elseif product === angular_product && name in (:J2, :Jz, :Jplus, :Jminus)
        suffix = Dict(:J2=>"2", :Jz=>"z", :Jplus=>"+", :Jminus=>"-")
        value = suffix[name]
        label = name === :J2 ? (latex ? "J^{2}" : "J²") : (latex ? "J_{" * value * "}" : "J_" * value)
    end
    if x.atom.data.label !== nothing
        mode = math_leaf(x.atom.data.label, latex; context, aliases)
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
        label = x.atom.kind === :generator ? math_generator(x, latex; context, aliases) : leaf(x.atom.name)
        return math_operator_label(label, x, latex; context)
    end
    x.op in (:globalidentity, :identity) && return latex ? "\\mathbb{I}" : "𝕀"
    # Ordinary math omits typed-zero boundaries; the signature remains inspectable.
    x.op === :zero && return "0"
    a = x.args
    if x.op === :occupation
        rendered=leaf(a[2])
        ns=occupation_tuple(a[1])
        replacements=map((c,n)->leaf(c)=>leaf(n),occupation_coordinates(ns),ns)
        return math_fence(replace(rendered,replacements...),latex)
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
        explicit_tensor = independent && (!tensor_operators || math_explicit(context))
        separator = explicit_tensor ? (latex ? " \\otimes " : " ⊗ ") : (latex ? " \\, " : " * ")
        result = child(a[1]) * separator * child(a[2])
        if isket(a[1]) && isbra(a[2]) && math_space_labels(context)
            return math_operator_label(math_fence(result, latex), x, latex; context)
        end
        return result
    elseif x.op === :scale
        coefficient, body = a
        quantum = body.op in (:add, :bound) ? fence(body) : leaf(body)
        isequal(coefficient, -1) && return "-" * quantum
        if coefficient isa Real && !(coefficient isa Symbolics.Num) && coefficient < 0
            return "-" * fence(-coefficient) * (latex ? "\\," : " ") * quantum
        end
        return fence(coefficient) * (latex ? "\\," : " ") * quantum
    elseif x.op === :add
        result = leaf(first(a))
        for term in Base.tail(a)
            rendered = leaf(term)
            result *= startswith(rendered, "-") ? " - " * chop(rendered; head=1, tail=0) : " + " * rendered
        end
        return result
    elseif x.op === :adjoint
        child = only(a)
        if child.atom !== nothing && child.atom.kind in (:ket, :eigenket)
            return math_state(child, latex; bra=true, context, aliases)
        end
        base = child.op === :atom && !math_space_labels(context) ? leaf(child) : fence(child)
        return base * (latex ? "^{\\dagger}" : "†")
    elseif x.op === :power
        base = a[1].op === :atom && !math_space_labels(context) ? leaf(a[1]) : fence(a[1])
        # Fence generators already rendered with a superscript, e.g. J² or a†.
        a[1].atom !== nothing && a[1].atom.kind === :generator && (a[1].atom.name in (:J2, :adag)) && (base = fence(a[1]))
        return latex ? base * "^{" * leaf(a[2]) * "}" : base * "^" * string(a[2])
    elseif x.op === :exp
        return (latex ? "\\exp" : "exp") * fence(only(a))
    elseif x.op === :partialtrace
        factors = join((math_space(h, latex; context) for h in a[2]), ", ")
        return (latex ? "\\operatorname{tr}_{" * factors * "}" : "tr[" * factors * "]") * fence(a[1])
    elseif x.op === :bound
        return math_bound(a..., latex; context, aliases)
    end
    return leaf(x.op) * math_fence(join(leaf.(a), ", "), latex)
end

Base.show(io::IO, x::QExpr) = print(io, math_expression(x, false; context=io))
Base.show(io::IO, ::MIME"text/plain", x::QExpr) = show(io, x)
