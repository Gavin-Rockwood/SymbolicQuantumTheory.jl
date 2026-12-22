const ALGEBRA_DISPLAY_LIMIT = 12
const ALGEBRA_RULE_PREVIEW = 4

algebra_display_line(value) = replace(string(value), '\n' => ' ', '\r' => ' ', '\t' => ' ')

function show_algebra_line(io::IO, title::AbstractString, counts)
    print(io, algebra_display_line(title))
    started = false
    for (label, count) in counts
        iszero(count) && continue
        noun = count == 1 ? label : label == "basis" ? "bases" : label * "s"
        print(io, started ? ", " : " (", count, ' ', algebra_display_line(noun))
        started = true
    end
    started && print(io, ')')
    return nothing
end

function show_algebra_summary(io::IO, latex::Bool, title::AbstractString, rows)
    visible = get(io, :compact, false) ? () :
              collect(Iterators.take(rows, ALGEBRA_DISPLAY_LIMIT + 1))
    omitted = length(visible) > ALGEBRA_DISPLAY_LIMIT
    shown = Iterators.take(visible, ALGEBRA_DISPLAY_LIMIT)
    if latex
        print(io, raw"$$\begin{gathered}\text{", latex_text(algebra_display_line(title)), '}')
        if !isempty(visible)
            print(io, raw" \\ \begin{aligned}")
            for (i, (label, body)) in enumerate(shown)
                i == 1 || print(io, raw" \\ ")
                print(io, raw"\text{", latex_text(algebra_display_line(label)), raw"}\quad & ", body)
            end
            omitted && print(io, raw" \\ & \text{More entries omitted}")
            print(io, raw"\end{aligned}")
        end
        print(io, raw"\end{gathered}$$")
    else
        print(io, algebra_display_line(title))
        width = maximum(row -> textwidth(algebra_display_line(first(row))), shown; init=0)
        for (label, body) in shown
            clean_label = algebra_display_line(label)
            print(io, "\n  ", clean_label, " "^(width - textwidth(clean_label) + 2),
                  algebra_display_line(body))
        end
        omitted && print(io, "\n  … more entries omitted")
    end
    return nothing
end

core_algebra_title(algebra::Algebra) =
    algebra.space === nothing ? "Algebra" : "Algebra on $(display_space_label(algebra.space))"

core_algebra_counts(algebra::Algebra) =
    ("product" => length(algebra.products), "action" => length(algebra.actions))

algebra_rule_plain(io, value) = diagram_plain(io, value)

function algebra_rule_plain(io, value::Union{Map,Point})
    method = value.method
    if method === concrete_point
        print(io, only(value.arguments))
    elseif method === concrete_map
        name = nameof(only(value.arguments))
        print(io, startswith(string(name), "#") ? "φ" : name)
    elseif method === evaluate
        applied, argument = value.arguments
        algebra_rule_plain(io, applied)
        print(io, '(')
        algebra_rule_plain(io, argument)
        print(io, ')')
    elseif method === (∘)
        print(io, '(')
        diagram_join(io, value.arguments, " ∘ ", algebra_rule_plain)
        print(io, ')')
    else
        diagram_plain(io, value)
    end
    return nothing
end

function show_algebra_rule(io::IO, latex::Bool, rule::RewriteRule)
    render = latex ? diagram_tex : algebra_rule_plain
    render(io, rule.from)
    print(io, latex ? raw" \longrightarrow " : " → ")
    render(io, rule.to)
    guards = length(rule.premises)
    if guards == 1 && simple_algebra_premise(only(rule.premises))
        condition = only(rule.premises)
        predicate = replace(string(condition.property.predicate), '_' => ' ')
        print(io, latex ? raw"\quad\text{(requires }" : " (requires ")
        render(io, condition.subject)
        latex ? print(io, raw"\text{ to be ", latex_text(predicate), ")}") :
                print(io, " to be ", predicate, ')')
    elseif guards > 0
        text = guards == 1 ? "(guarded by 1 premise)" : "(guarded by $guards premises)"
        latex ? print(io, raw"\quad\text{", text, '}') : print(io, ' ', text)
    end
    return nothing
end

function simple_algebra_premise(condition)
    property = condition.property
    property.predicate isa Symbol && isempty(property.parameters) || return false
    subject = condition.subject
    return subject isa Union{Symbol,Number} ||
           (subject isa Union{Map,Point} && subject.method === identity)
end

algebra_summary_text(latex, text) = latex ? raw"\text{" * latex_text(text) * "}" : text

function core_algebra_rows(io::IO, latex::Bool, algebra::Algebra)
    rows = Pair{String,String}[]
    for (label, rules) in (("Products", algebra.products), ("Actions", algebra.actions))
        isempty(rules) && continue
        count = length(rules)
        index = 1
        for _ in 1:ALGEBRA_RULE_PREVIEW
            index > count && break
            heading = index == 1 ? "$label ($count)" : ""
            rule = rules[index]
            if rule isa ParametricRule
                start = index
                while index <= count && rules[index] isa ParametricRule
                    index += 1
                end
                group = index - start
                text = group == 1 ? "(parametric rule)" : "($group parametric rules)"
                body = algebra_summary_text(latex, text)
            else
                body = sprint(show_algebra_rule, latex, rule; context=io)
                index += 1
            end
            push!(rows, heading => body)
        end
        remaining = count - index + 1
        if remaining > 0
            suffix = remaining == 1 ? "rule" : "rules"
            text = "$remaining more $suffix"
            body = latex ? raw"\cdots\ " * algebra_summary_text(true, text) : "… $text"
            push!(rows, "" => body)
        end
    end
    return rows
end

Base.show(io::IO, algebra::Algebra) =
    show_algebra_line(io, core_algebra_title(algebra), core_algebra_counts(algebra))

function Base.show(io::IO, ::MIME"text/plain", algebra::Algebra)
    get(io, :compact, false) && return show(io, algebra)
    return show_algebra_summary(io, false, core_algebra_title(algebra),
                                core_algebra_rows(io, false, algebra))
end

function Base.show(io::IO, ::MIME"text/latex", algebra::Algebra)
    compact = get(io, :compact, false)
    title = compact ? sprint(show, algebra; context=io) : core_algebra_title(algebra)
    rows = compact ? () : core_algebra_rows(io, true, algebra)
    return show_algebra_summary(io, true, title, rows)
end
