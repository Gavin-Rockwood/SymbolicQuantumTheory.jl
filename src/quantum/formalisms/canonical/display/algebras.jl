canonical_operator_summary_label(name, latex) =
    latex ? latex_operator_label(name) : quantum_algebra_label(name, false)

function canonical_operator_preview(name, expression, latex)
    label = canonical_operator_summary_label(name, latex)
    expression.method === identity || return label
    value = only(expression.arguments)
    value isa CanonicalLeaf || return label
    traits = String[]
    any(property -> property.predicate === :self_adjoint, value.properties) && push!(traits, "Hermitian")
    contraction_declared_unitary(value, canonical_role(value)) && push!(traits, "Unitary")
    isempty(traits) && return label
    return label * (latex ? raw"\;" : " ") * quantum_algebra_text("(" * join(traits, ", ") * ")", latex)
end

function canonical_domain_preview(domain, latex)
    if domain === ℤ
        return latex ? raw"\mathbb{Z}" : "ℤ"
    elseif domain === ℂ
        return latex ? raw"\mathbb{C}" : "ℂ"
    elseif domain === ℕ₀
        return latex ? raw"\mathbb{N}_0" : "ℕ₀"
    elseif domain isa HalfIntegers
        lower = domain.lower
        return latex ? raw"\bigl(\tfrac12\mathbb{Z}\bigr)_{\ge " * sprint(show_latex_atom, lower) * "}" :
               "½ℤ ∩ [$lower, ∞)"
    elseif domain isa Union{AbstractUnitRange{<:Integer},StepRange{<:Integer}}
        return quantum_algebra_text(domain, latex)
    elseif domain isa Tuple && all(v -> v isa Union{Symbol,Integer,Rational}, domain)
        shown = quantum_algebra_preview(v -> quantum_algebra_text(v, latex), domain, latex)
        return latex ? raw"\{" * shown * raw"\}" : "{" * shown * "}"
    end
    return nothing
end

function canonical_family_preview(name, declared, latex)
    label = quantum_algebra_label(name, latex)
    declared isa DeclaredBasisFamily || return label
    separator = latex ? raw"\in " : " ∈ "
    domains = quantum_algebra_preview(pairs(declared.index_domains), latex; separator=", ") do (index, domain)
        value = canonical_domain_preview(domain, latex)
        name = quantum_algebra_label(index, latex)
        return value === nothing ? name : name * separator * value
    end
    return label * "(" * domains * ")"
end

function canonical_summary_preview(value, latex)
    if value isa CanonicalExpr
        if value.method === identity
            atom = only(value.arguments)
            atom isa CanonicalLeaf && atom.method === identitymap &&
                return canonical_role(atom) isa OperatorRole ?
                       canonical_operator_summary_label(:I, latex) : quantum_algebra_label(:I, latex)
        end
        reasonable_expression_size(value, Ref(28)) || return quantum_algebra_text("expression", latex)
        return sprint(latex ? show_quantum_latex : show, value; context=:compact => true)
    elseif value isa Union{Number,Symbol,ScalarQuotient}
        return latex ? sprint(show_latex_atom, value) : quantum_algebra_text(value)
    end
    return quantum_algebra_text("value", latex)
end

function reasonable_expression_size(expr::CanonicalExpr, remaining)
    remaining[] -= 1
    remaining[] >= 0 || return false
    if expr.method === identity
        value = only(expr.arguments)
        return value isa Union{Number,Symbol,ScalarQuotient} ||
               (value isa CanonicalLeaf && value.method in (identity, identitymap, zero))
    end
    return expr.method in ((+), (*), (-), adjoint) &&
           all(arg -> arg isa CanonicalExpr && reasonable_expression_size(arg, remaining), expr.arguments)
end

function canonical_operator_domain_preview(domain, latex)
    if domain isa FamilyRange
        lower = quantum_algebra_text(domain.lower)
        upper = quantum_algebra_text(domain.upper)
        written = isone(domain.step) ? "$lower:$upper" : "$lower:$(domain.step):$upper"
        return quantum_algebra_text(written, latex)
    elseif domain isa Union{Symbol,AbstractRange}
        return quantum_algebra_text(domain, latex)
    elseif domain isa Tuple
        shown = quantum_algebra_preview(value -> quantum_algebra_text(value, latex), domain, latex)
        return latex ? raw"\{" * shown * raw"\}" : "{" * shown * "}"
    end
    return canonical_domain_preview(domain, latex)
end

function canonical_operator_family_preview(name, family, latex)
    label = canonical_operator_summary_label(name, latex)
    domains = family.check_indices isa OperatorIndexCheck ? family.check_indices.domains :
              map(_ -> nothing, family.parameters)
    parameters = join(map(family.parameters, domains) do index, domain
        parameter = quantum_algebra_label(index, latex)
        domain === nothing && return parameter
        separator = latex ? raw"\in " : " ∈ "
        return parameter * separator * canonical_operator_domain_preview(domain, latex)
    end, ", ")
    traits = String[]
    any(property -> property.predicate === :self_adjoint, family.properties) && push!(traits, "Hermitian")
    any(property -> property.predicate === :unitary, family.properties) && push!(traits, "Unitary")
    preview = label * "(" * parameters * ")"
    isempty(traits) && return preview
    return preview * (latex ? raw"\;" : " ") *
           quantum_algebra_text("(" * join(traits, ", ") * ")", latex)
end

function canonical_pattern_preview(pattern, latex)
    pattern isa OperatorFamilyPattern || return canonical_summary_preview(pattern, latex)
    label = canonical_operator_summary_label(pattern.name, latex)
    parameters = join((canonical_summary_preview(index, latex) for index in pattern.indices), ", ")
    suffix = pattern.adjointed ? (latex ? raw"^{\dagger}" : "†") : ""
    return label * "(" * parameters * ")" * suffix
end

function canonical_indexed_relation_preview(rule, latex)
    word(patterns) = join((canonical_pattern_preview(pattern, latex) for pattern in patterns),
                          latex ? raw"\," : " * ")
    separator = latex ? raw"\to " : " → "
    left = if rule.kind === :product
        word(rule.patterns)
    else
        a, b = map(word, rule.patterns)
        if rule.kind === :commutator
            "[$a, $b]"
        elseif rule.kind === :anticommutator
            latex ? raw"\{" * "$a, $b" * raw"\}" : "{$a, $b}"
        else
            word(first(rule.patterns))
        end
    end
    rule.kind === :equality && (separator = " = ")
    return left * separator * quantum_algebra_text(rule.declaration, latex)
end

function canonical_summary_rule(rule, category, latex)
    rule isa IndexedQuantumRelation && return canonical_indexed_relation_preview(rule, latex)
    if rule isa Union{Pair,RewriteRule}
        lhs, rhs, premises = quantum_rule_parts(rule)
        if category === :commutators
            left, right = first(lhs.arguments).arguments
            a, b = canonical_summary_preview(left, latex), canonical_summary_preview(right, latex)
            left_display = "[$a, $b]"
        else
            left_display = canonical_summary_preview(lhs, latex)
        end
        arrow = latex ? raw"\to " : " → "
        condition = isempty(premises) ? "" : (latex ? raw"\;\text{(conditional)}" : " (conditional)")
        return left_display * arrow * canonical_summary_preview(rhs, latex) * condition
    end
    if rule isa ParametricQuantumProduct
        lhs = join((canonical_pattern_preview(pattern, latex) for pattern in rule.patterns),
                   latex ? raw"\," : " * ")
        return lhs * (latex ? raw"\quad" : " ") * quantum_algebra_text("(parameterized rule)", latex)
    end
    return quantum_algebra_text("opaque rule", latex)
end

function quantum_algebra_display_rows(value::QAlgebra{CanonicalQuantumMechanics}, latex)
    rows = Pair{String,String}["Formalism" => quantum_algebra_text("CanonicalQuantumMechanics", latex)]
    members = getfield(value, :_members)
    operators = get(members, :operators, (;))
    if !isempty(operators)
        push!(rows, "Operators" => quantum_algebra_preview(pairs(operators), latex; limit=6) do (name, expression)
            canonical_operator_preview(name, expression, latex)
        end)
    end
    order = get(getfield(value, :_rules), :order, ())
    if !isempty(order)
        body = quantum_algebra_preview(entry -> canonical_summary_preview(entry, latex), order, latex;
                                       separator=latex ? raw"\prec " : " ≺ ")
        push!(rows, "Order" => body)
    end
    operator_families = get(members, :operator_families, (;))
    if !isempty(operator_families)
        push!(rows, "Operator families" => quantum_algebra_preview(pairs(operator_families), latex) do (name, family)
            canonical_operator_family_preview(name, family, latex)
        end)
    end
    families = get(members, :families, (;))
    for (kind, label) in ((:basis, "Bases"), (:family, "Families"), (:eigenfamily, "Eigenfamilies"))
        entries = Iterators.filter(pairs(families)) do (_, declaration)
            (declaration isa DeclaredBasisFamily ? declaration.reference.kind : :family) === kind
        end
        body = quantum_algebra_preview(pairs -> canonical_family_preview(pairs..., latex), entries, latex)
        isempty(body) || push!(rows, label => body)
    end
    derived = get(members, :derived, (;))
    if !isempty(derived)
        push!(rows, "Derived" => quantum_algebra_preview(pairs(derived), latex) do (name, expression)
            operator = expression isa CanonicalExpr && first(quantum_coverage_operand(expression)) === :operator
            label = operator ? canonical_operator_summary_label(name, latex) : quantum_algebra_label(name, latex)
            label * " = " * canonical_summary_preview(expression, latex)
        end)
    end

    adjoints = Iterators.filter(rule -> rule isa ParametricQuantumAdjoint ||
                                      !isequal(first(rule), last(rule)), value.adjoints)
    body = quantum_algebra_preview(adjoints, latex) do rule
        if rule isa ParametricQuantumAdjoint
            name = canonical_pattern_preview(rule.pattern, latex)
            return name * (latex ? raw"^{\dagger}\quad" : "† ") *
                   quantum_algebra_text("(parameterized rule)", latex)
        end
        operator, partner = rule
        left, right = canonical_summary_preview(operator, latex), canonical_summary_preview(partner, latex)
        return left * (latex ? raw"^{\dagger} = " : "† = ") * right
    end
    isempty(body) || push!(rows, "Adjoints" => body)
    if hasproperty(value, :identities) && !isempty(value.identities)
        push!(rows, "Identities" => quantum_algebra_preview(value.identities, latex) do equation
            canonical_summary_preview(equation.left, latex) * " = " *
            canonical_summary_preview(equation.right, latex)
        end)
    end
    if !isempty(value.traces)
        push!(rows, "Traces" => quantum_algebra_preview(value.traces, latex) do rule
            lhs, rhs, premises = quantum_rule_parts(rule)
            operator = canonical_summary_preview(lhs, latex)
            condition = isempty(premises) ? "" : (latex ? raw"\;\text{(conditional)}" : " (conditional)")
            return (latex ? raw"\operatorname{tr}" : "tr") *
                   "($operator) = " * canonical_summary_preview(rhs, latex) * condition
        end)
    end
    for (category, title) in ((:products, "Products"), (:commutator, "Commutators"),
                              (:anticommutator, "Anticommutators"), (:equality, "Relations"))
        entries = if category === :products
            value.products
        else
            Iterators.filter(value.commutators) do rule
                rule isa IndexedQuantumRelation ? rule.kind === category : category === :commutator
            end
        end
        summary_category = category === :commutator ? :commutators : category
        body = quantum_algebra_preview(rule -> canonical_summary_rule(rule, summary_category, latex),
                                       entries, latex)
        isempty(body) || push!(rows, title => body)
    end
    canonical_action_display_rows!(rows, value.actions, families, latex)

    return rows
end

function canonical_action_display_rows!(rows, actions, families, latex)
    for (name, family) in Iterators.take(pairs(families), ALGEBRA_RULE_PREVIEW)
        for (eigen, label) in ((true, "Diagonal on $name"), (false, "Actions on $name"))
            rules = Iterators.filter(actions) do rule
                rule isa BoundParametricBasisAction && return !eigen && rule.family === family
                rule isa BasisActionRule && rule.family === family &&
                    rule.operator !== nothing && rule.eigen === eigen
            end
            body = quantum_algebra_preview(rules, latex; separator=latex ? raw",\quad " : ", ") do rule
                return rule isa BoundParametricBasisAction ?
                       canonical_pattern_preview(rule.rule.pattern, latex) :
                       canonical_summary_preview(rule.operator, latex)
            end
            isempty(body) || push!(rows, label => body)
        end
    end
    fixed = Iterators.filter(rule -> rule isa Union{Pair,RewriteRule}, actions)
    body = quantum_algebra_preview(rule -> canonical_summary_rule(rule, :actions, latex), fixed, latex)
    isempty(body) || push!(rows, "Actions" => body)
    opaque = count(actions) do rule
        rule isa BoundParametricBasisAction && return !any(family -> rule.family === family, values(families))
        rule isa BasisActionRule && return rule.operator !== nothing &&
                                            !any(family -> rule.family === family, values(families))
        return !(rule isa Union{Pair,RewriteRule})
    end
    if opaque > 0
        noun = opaque == 1 ? "rule" : "rules"
        push!(rows, "Other actions" => quantum_algebra_text("$opaque opaque $noun", latex))
    end
    return rows
end
