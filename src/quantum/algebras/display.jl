function quantum_algebra_display_title(value::QAlgebra)
    space = quantum_algebra_space_name(value)
    return space === nothing ? "QAlgebra" : "QAlgebra on $space"
end

quantum_algebra_text(value) = algebra_display_line(value)
quantum_algebra_text(value, latex::Bool) =
    latex ? raw"\text{" * latex_text(value) * "}" : quantum_algebra_text(value)
quantum_algebra_label(value::Symbol, latex::Bool) =
    latex ? latex_label(value) : quantum_algebra_text(value)

function quantum_algebra_preview(render, entries, latex; limit=ALGEBRA_RULE_PREVIEW, separator=nothing)
    preview = collect(Iterators.take(entries, limit + 1))
    visible = map(render, Iterators.take(preview, limit))
    omitted = length(preview) > limit
    delimiter = separator === nothing ? (latex ? raw",\quad " : "; ") : separator
    suffix = omitted ? delimiter * (latex ? raw"\ldots" : "…") : ""
    return join(visible, delimiter) * suffix
end

function quantum_algebra_display_rows(value::QAlgebra{F}, latex) where {F}
    rows = Pair{String,String}["Formalism" => quantum_algebra_text(nameof(F), latex)]
    for (name, group) in pairs(getfield(value, :_members))
        isempty(group) && continue
        body = quantum_algebra_preview(key -> quantum_algebra_label(key, latex), keys(group), latex)
        push!(rows, titlecase(string(name)) => body)
    end
    for (name, entries) in pairs(getfield(value, :_rules))
        isempty(entries) && continue
        label = length(entries) == 1 ? "1 rule" : "$(length(entries)) rules"
        push!(rows, titlecase(string(name)) => quantum_algebra_text(label, latex))
    end
    return rows
end

function show_quantum_algebra(io::IO, value::QAlgebra, latex)
    compact = get(io, :compact, false)
    compact && !latex && return show(io, value)
    title = compact ? sprint(show, value; context=io) : quantum_algebra_display_title(value)
    rows = compact ? () : quantum_algebra_display_rows(value, latex)
    return show_algebra_summary(io, latex, title, rows)
end

Base.show(io::IO, ::MIME"text/plain", value::QAlgebra) = show_quantum_algebra(io, value, false)
Base.show(io::IO, ::MIME"text/latex", value::QAlgebra) = show_quantum_algebra(io, value, true)
