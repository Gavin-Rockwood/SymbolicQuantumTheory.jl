latex_family_index(value) = value
function latex_family_index(value::Complex{Symbolics.Num})
    atom = complex_substitution_atom(value)
    return atom === nothing ? value : Symbolics.Num(atom)
end

latex_label(label::BasisKetLabel) = latex_label(map(latex_family_index, basis_indices(label)))

const OPERATOR_SUBSCRIPT_GLYPHS = "₀₁₂₃₄₅₆₇₈₉₊₋"
const OPERATOR_SUPERSCRIPT_GLYPHS = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻"
const OPERATOR_SCRIPT_TRANSLATIONS = (
    Tuple(c => d for (c, d) in zip(OPERATOR_SUBSCRIPT_GLYPHS, "0123456789+-"))...,
    Tuple(c => d for (c, d) in zip(OPERATOR_SUPERSCRIPT_GLYPHS, "0123456789+-"))...,
)

function latex_operator_label(name::Symbol)
    # Keep mathematical scripts outside the hat and leave literal underscores escaped.
    spelling = string(name)
    suffix = match(r"^(.+?)([₀₁₂₃₄₅₆₇₈₉₊₋⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+)$", spelling)
    suffix === nothing && return raw"\hat{" * latex_label(name) * "}"
    stem, scripts = suffix.captures
    lower = replace(filter(c -> c in OPERATOR_SUBSCRIPT_GLYPHS, scripts),
                    OPERATOR_SCRIPT_TRANSLATIONS...)
    upper = replace(filter(c -> c in OPERATOR_SUPERSCRIPT_GLYPHS, scripts),
                    OPERATOR_SCRIPT_TRANSLATIONS...)
    subscript = isempty(lower) ? "" : "_{$lower}"
    superscript = isempty(upper) ? "" : "^{$upper}"
    return raw"\hat{" * latex_label(Symbol(stem)) * "}" * subscript * superscript
end

function latex_operator_label(label::OperatorFamilyLabel)
    is_mode_operator_label(label) && return sprint(show_latex_mode_operator, label)
    name = latex_operator_label(operator_family_name(label))
    indices = latex_label(map(latex_family_index, operator_family_indices(label)))
    return name * raw"\left(" * indices * raw"\right)"
end

latex_label(label::OperatorFamilyLabel) = latex_operator_label(label)
show_latex_atom(io::IO, label::OperatorFamilyLabel) = print(io, latex_operator_label(label))

function Base.show(io::IO, label::OperatorFamilyLabel)
    print(io, operator_family_name(label), '(')
    join(io, operator_family_indices(label), ", ")
    print(io, ')')
end

function show_latex_atom(io::IO, spectrum::Spec)
    print(io, raw"\operatorname{Spec}\!\left(")
    show_quantum_latex(io, spectrum.operator)
    print(io, raw"\right)")
end

function Base.show(io::IO, ::MIME"text/latex", spectrum::Spec)
    print(io, raw"$$")
    show_latex_atom(io, spectrum)
    print(io, raw"$$")
end

function Base.show(io::IO, label::BasisKetLabel)
    print(io, basis_name(label), '(')
    join(io, basis_indices(label), ",")
    print(io, ')')
end

dirac_family_name(label) = nothing
dirac_family_name(label::BasisKetLabel) = basis_name(label)

same_dirac_family(left, right) =
    dirac_family_name(left) === nothing && dirac_family_name(right) === nothing
same_dirac_family(left::BasisKetLabel, right::BasisKetLabel) =
    isequal(basis_reference(left), basis_reference(right))

function show_dirac_subscript(io, label, system, render_system)
    family = dirac_family_name(label)
    family === nothing && system === nothing && return
    print(io, "_{")
    family === nothing || print(io, raw"\mathrm{", latex_text(family), '}')
    if system !== nothing
        family === nothing || print(io, ',')
        render_system(io, system)
    end
    print(io, '}')
end

function eigenstate_notation(label, scope, system)
    label isa BasisKetLabel || return false
    algebra = quantum_display_algebra(scope, system)
    algebra === nothing && return false
    return any(algebra.actions) do rule
        rule isa BasisActionRule && rule.eigen && rule.family isa DeclaredBasisFamily &&
            (rule.build isa InferredEigenvalue || rule.build isa StandaloneEigenvalue) &&
            isequal(rule.family.reference, basis_reference(label))
    end
end

function latex_dirac_label(name, spectral)
    spectral || return latex_label(name)
    base = sprint(show_latex_atom, Symbolics.variable(basis_name(name)))
    return "{" * base * "}_" * latex_label(name)
end

function show_eigenvalue_factor(io, value)
    value isa Symbolics.Num || return false
    term = Symbolics.value(value)
    TermInterface.iscall(term) || return false
    op = TermInterface.operation(term)
    op isa EigenvalueSymbol || return false
    print(io, '{')
    show_latex_atom(io, Symbolics.variable(op.name))
    print(io, '}')
    indices = Tuple(Symbolics.Num(x) for x in TermInterface.arguments(term))
    isempty(indices) || print(io, "_", latex_label(indices))
    return true
end

function show_dirac(io::IO, name, kind, spectral=false)
    label = latex_dirac_label(name, spectral)
    if kind === :ket
        print(io, raw"\lvert", label, raw"\rangle")
    elseif kind === :bra
        print(io, raw"\langle", label, raw"\rvert")
    else
        print(io, label)
    end
end

function map_basis_label(map::CanonicalLeaf)
    role = canonical_role(map)
    role isa Union{KetRole,BraRole} || return nothing
    atom = map.method === adjoint ? first(map.arguments) : map
    atom isa CanonicalLeaf && atom.method === identity && length(atom.arguments) == 1 || return nothing
    label = canonical_label(atom)
    return label isa BasisKetLabel ? label : nothing
end

function named_quantum_atom(expr::CanonicalExpr)
    expr.method === identity && length(expr.arguments) == 1 || return nothing
    atom = only(expr.arguments)
    atom isa CanonicalLeaf || return nothing
    label = map_basis_label(atom)
    label === nothing || return label, canonical_role(atom)
    if atom.method === ket_from_vector
        vector = only(atom.arguments)
        if vector isa Point && vector.method === basis_vector && vector.arguments[2] isa Symbolics.Num
            return (vector.arguments[2],), canonical_role(atom)
        end
    end
    atom.method === identity && length(atom.arguments) == 1 || return nothing
    name = canonical_label(atom)
    role = canonical_role(atom)
    return name isa Union{Symbol,OperatorFamilyLabel} || (role isa KetRole && name isa Tuple) ? (name, role) : nothing
end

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

function quantum_atom_role(expr)
    named = named_quantum_atom(expr)
    if named === nothing && expr.method === adjoint
        named = named_quantum_atom(only(expr.arguments))
    end
    return named === nothing ? nothing : last(named)
end

quantum_role_system(role) = nothing
quantum_role_system(role::Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole}) = role.system
quantum_atom_system(expr) = quantum_role_system(quantum_atom_role(expr))

function quantum_instance_name(algebra)
    algebra === nothing && return nothing
    factory = getfield(algebra, :_factory)
    factory isa EigenScope && return quantum_instance_name(factory.parent)
    return factory isa QuantumDeclarationFactory ? factory.instance_name : nothing
end

quantum_display_algebra(scope, system) = nothing
quantum_display_algebra(scope::Union{CanonicalAlgebra,JointAlgebra}, system) =
    quantum_algebra_for(scope, system)

function quantum_display_system(system, expr, scope, all_systems)
    system === nothing && return nothing
    for binding in (expr.algebra, scope)
        name = quantum_instance_name(quantum_display_algebra(binding, system))
        name === nothing || return name
    end
    return all_systems ? system : nothing
end

struct QuantumLatexContext
    scope::Union{Nothing,QuantumAlgebraContext}
    all_systems::Bool
    general_state_systems::Vector{AbstractSpace}
end

function collect_general_state_systems!(systems, expr::CanonicalExpr)
    if is_held_binding(expr.method)
        collect_general_state_systems!(systems, only(expr.arguments).body)
    elseif expr.method === identity
        value = only(expr.arguments)
        if value isa CanonicalLeaf
            role = canonical_role(value)
            if role isa Union{KetRole,BraRole} && map_basis_label(value) === nothing
                push!(systems, role.system)
            end
        end
    else
        for child in expr.arguments
            child isa CanonicalExpr && collect_general_state_systems!(systems, child)
        end
    end
    return systems
end

function latex_dirac_family(label, system, expr, context)
    label isa BasisKetLabel || return nothing
    reference = basis_reference(label)
    reference.kind === :basis && system !== nothing || return reference.name
    any(isequal(system), context.general_state_systems) && return reference.name

    algebra = quantum_display_algebra(expr.algebra, system)
    algebra === nothing && (algebra = quantum_display_algebra(context.scope, system))
    algebra === nothing && return reference.name
    families = getfield(algebra, :_members).families
    basis = get(families, reference.name, nothing)
    basis isa DeclaredBasisFamily && isequal(basis.reference, reference) && basis.orthonormal ||
        return reference.name
    basis_count = count(values(families)) do family
        family isa DeclaredBasisFamily && family.reference.kind === :basis
    end
    return basis_count == 1 ? nothing : reference.name
end

function show_quantum_labels(io, system, family=nothing)
    if system !== nothing
        print(io, "_{")
        show_latex_system(io, system)
        print(io, '}')
    end
    family === nothing || print(io, raw"^{(\mathrm{", latex_text(family), "})}")
end

function matching_dirac_pair(left, right, bra, ket)
    bra !== nothing && bra[2] === :bra && ket !== nothing && ket[2] === :ket &&
        same_dirac_family(bra[1], ket[1]) || return false
    p, q = quantum_atom_role(left), quantum_atom_role(right)
    return isequal(p.system, q.system) && isequal(p.pairing, q.pairing)
end

plain_symbolic_sum(expr::CanonicalExpr) =
    quantum_literal_scalar(expr) && only(expr.arguments) isa Symbolics.Num &&
    latex_scalar_sum(only(expr.arguments))

function quantum_product_display_indices(operands)
    indices = eachindex(operands)
    any(quantum_literal_scalar, operands) || return indices
    scalars = filter(i -> quantum_literal_scalar(operands[i]), indices)
    return (scalars..., filter(i -> !quantum_literal_scalar(operands[i]), indices)...)
end

function quantum_operator_run(operands, start)
    start < length(operands) || return 1
    base = operands[start]
    same_rewrite_order(base, operands[start + 1]) || return 1
    first(quantum_coverage_operand(base)) === :operator || return 1
    stop = start + 1
    while stop < length(operands) && same_rewrite_order(base, operands[stop + 1])
        stop += 1
    end
    return stop - start + 1
end

function contains_display_operator_power(expr::CanonicalExpr)
    expr.method === identity && return false
    expr.method === (*) &&
        any(i -> quantum_operator_run(expr.arguments, i) > 1, eachindex(expr.arguments)) && return true
    return any(child -> child isa CanonicalExpr && contains_display_operator_power(child), expr.arguments)
end

quantum_power_needs_parentheses(operand) =
    operand.method in (adjoint, -, *, ^) || is_operator_function(operand.method) ||
    is_held_binding(operand.method)

function show_quantum_power(io, operand, degree, context)
    grouped = quantum_power_needs_parentheses(operand)
    print(io, grouped ? raw"\left(" : "{")
    if operand.method === adjoint && quantum_atom_role(operand) isa OperatorRole
        print(io, '{')
        show_quantum_latex(io, only(operand.arguments), context)
        print(io, raw"}^{\dagger}")
    else
        show_quantum_latex(io, operand, context)
    end
    print(io, grouped ? raw"\right)" : "}", "^{")
    if degree isa CanonicalExpr
        show_quantum_latex(io, degree, context; group_sum=false)
    else
        print(io, degree)
    end
    print(io, '}')
end

function quantum_term_negative(expr)
    expr.method === (-) && return true
    if expr.method === (*)
        index = findfirst(quantum_literal_scalar, expr.arguments)
        index === nothing && return false
        expr = expr.arguments[index]
    end
    return quantum_literal_scalar(expr) && latex_scalar_negative(only(expr.arguments))
end

function show_quantum_product(io::IO, operands, context; positive=false)
    indices = quantum_product_display_indices(operands)
    if length(indices) > 1 && quantum_literal_scalar(operands[indices[1]]) &&
       !quantum_literal_scalar(operands[indices[2]])
        value = only(operands[indices[1]].arguments)
        if value isa Union{LatexRealScalar,LatexComplexScalar} &&
           (isone(value) || value == -1)
            !positive && value == -1 && print(io, '-')
            indices = indices[2:end]
            positive = false
        end
    end
    position = 1
    while position <= length(indices)
        index = indices[position]
        operand = operands[index]
        if position > 1
            adjacent_scalars = quantum_literal_scalar(operands[indices[position - 1]]) && quantum_literal_scalar(operand)
            print(io, adjacent_scalars ? raw" \cdot " : raw"\,")
        end
        left = dirac_atom(operand)
        following = position < length(indices) ? operands[indices[position + 1]] : nothing
        right = following === nothing ? nothing : dirac_atom(following)
        if right !== nothing && matching_dirac_pair(operand, following, left, right)
            physical = quantum_atom_system(operand)
            spectral = eigenstate_notation(left[1], context.scope, physical)
            print(io, raw"\langle", latex_dirac_label(left[1], spectral),
                  raw"\mid", latex_dirac_label(right[1], spectral), raw"\rangle")
            system = quantum_display_system(physical, operand, context.scope, context.all_systems)
            if system === nothing
                system = quantum_display_system(physical, following, context.scope, context.all_systems)
            end
            family = spectral ? nothing : latex_dirac_family(left[1], physical, operand, context)
            show_quantum_labels(io, system, family)
            position += 2
        elseif quantum_literal_scalar(operand)
            value = only(operand.arguments)
            show_eigenvalue_factor(io, value) ||
                show_latex_factor(io, positive && position == 1 ? latex_magnitude(value) : value;
                                  leading=position == 1)
            position += 1
        else
            count = quantum_operator_run(operands, index)
            if count > 1
                show_quantum_power(io, operand, count, context)
            else
                grouped = is_held_binding(operand.method)
                grouped && print(io, raw"\left(")
                show_quantum_latex(io, operand, context)
                grouped && print(io, raw"\right)")
            end
            position += count
        end
    end
end

show_latex_system(io, system) = print(io, latex_label(Symbol(display_space_label(system))))

quantum_latex_context(expr) =
    QuantumLatexContext(expr.algebra, requires_joint_path(expr),
                        collect_general_state_systems!(AbstractSpace[], expr))

show_quantum_latex(io::IO, expr::CanonicalExpr) =
    show_quantum_latex(io, expr, quantum_latex_context(expr))

quantum_summand_sign(index, negative) =
    index == 1 ? (negative ? "-" : "") : (negative ? " - " : " + ")

function show_quantum_summand(io, term, index, context)
    negative = term isa CanonicalExpr ? quantum_term_negative(term) : term.negative
    print(io, quantum_summand_sign(index, negative))
    if term isa CanonicalExpr
        show_quantum_latex(io, term, context; positive=negative)
    else
        show_quantum_product(io, term.factors, context)
    end
end

function show_quantum_latex(io::IO, expr::CanonicalExpr, context::QuantumLatexContext; positive=false, group_sum=true)
    atom = dirac_atom(expr)
    if atom !== nothing
        role = quantum_atom_role(expr)
        physical = quantum_role_system(role)
        system = quantum_display_system(physical, expr, context.scope, context.all_systems)
        label = first(atom)
        if label isa OperatorFamilyLabel && is_mode_operator_label(label)
            return show_latex_mode_operator(io, label, system)
        end
        spectral = eigenstate_notation(label, context.scope, physical)
        family = spectral ? nothing : latex_dirac_family(label, physical, expr, context)
        grouped = system !== nothing && atom[2] === :ordinary
        grouped && print(io, '{')
        if role isa Union{OperatorRole,RestrictedOperatorRole}
            print(io, latex_operator_label(first(atom)))
        else
            show_dirac(io, atom..., spectral)
        end
        grouped && print(io, '}')
        show_quantum_labels(io, system, family)
    elseif expr.method === identity && length(expr.arguments) == 1
        value = only(expr.arguments)
        if value isa CanonicalLeaf && value.method === ptrace
            show_latex_partial_trace(io, value)
        elseif value isa CanonicalLeaf
            role = canonical_role(value)
            if value.method === zero
                print(io, '0')
            elseif value.method === identitymap
                print(io, role isa OperatorRole ? latex_operator_label(:I) : raw"\mathrm{I}")
            elseif role isa Union{OperatorRole,RestrictedOperatorRole}
                diagram_tex(io, value)
            else
                show_latex_atom(io, value)
            end
            physical = quantum_role_system(role)
            show_quantum_labels(io, quantum_display_system(physical, expr, context.scope, context.all_systems))
        else
            show_latex_atom(io, positive ? latex_magnitude(value) : value)
        end
    elseif expr.method === (^)
        show_quantum_power(io, expr.arguments..., context)
    elseif is_held_binding(expr.method)
        show_bound_expression_latex(io, expr.method, only(expr.arguments), context)
    elseif is_operator_function(expr.method)
        print(io, '\\', nameof(expr.method), raw"\left(")
        show_quantum_latex(io, only(expr.arguments), context; group_sum=false)
        print(io, raw"\right)")
    elseif expr.method === adjoint && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        print(io, raw"\left(")
        show_quantum_latex(io, only(expr.arguments), context)
        print(io, raw"\right)^{\dagger}")
    elseif expr.method in (+, *) && all(value -> value isa CanonicalExpr, expr.arguments)
        if expr.method === (*)
            show_quantum_product(io, expr.arguments, context; positive)
        else
            coefficient, operands = quantum_sum_parts(expr.arguments)
            if coefficient !== nothing
                show_latex_factor(io, coefficient)
                print(io, raw"\,")
                group_sum = true
            end
            group_sum && print(io, raw"\left(")
            for (index, operand) in pairs(operands)
                show_quantum_summand(io, operand, index, context)
            end
            group_sum && print(io, raw"\right)")
        end
    elseif expr.method === (-) && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        operand = only(expr.arguments)
        positive || print(io, '-')
        grouped = quantum_term_negative(operand) ||
                  (quantum_literal_scalar(operand) && latex_scalar_sum(only(operand.arguments)))
        grouped && print(io, raw"\left(")
        show_quantum_latex(io, operand, context)
        grouped && print(io, raw"\right)")
    else
        show_latex_atom(io, expr)
    end
end

function Base.show(io::IO, ::MIME"text/latex", values::AbstractVecOrMat{CanonicalExpr})
    print(io, raw"$$\begin{bmatrix}")
    if !isempty(values)
        rows, columns = axes(values, 1), axes(values, 2)
        for row in rows
            row == first(rows) || print(io, raw" \\ ")
            for col in columns
                col == first(columns) || print(io, " & ")
                show_quantum_latex(io, values[row, col])
            end
        end
    end
    print(io, raw"\end{bmatrix}$$")
end

function show_plain_dirac(io, label, kind, system=nothing; render_system=print)
    family = dirac_family_name(label)
    indices = label isa BasisKetLabel ? basis_indices(label) : label
    print(io, kind === :ket ? "|" : kind === :bra ? "⟨" : "")
    indices isa Tuple ? join(io, indices, ",") : print(io, indices)
    print(io, kind === :ket ? "⟩" : kind === :bra ? "|" : "")
    if family !== nothing || system !== nothing
        print(io, '[')
        family === nothing || print(io, family)
        if system !== nothing
            family === nothing || print(io, ',')
            render_system(io, system)
        end
        print(io, ']')
    end
end

function show_plain_quantum_power(io, base, degree, scope, all_systems)
    grouped = quantum_power_needs_parentheses(base)
    grouped && print(io, '(')
    show_labelled_quantum(io, base, scope, all_systems)
    grouped && print(io, ')')
    print(io, '^')
    if degree isa CanonicalExpr
        raw = scalar_raw(only(degree.arguments))
        simple = raw isa SymbolicUtils.BasicSymbolic ? SymbolicUtils.issym(raw) :
                 raw isa Integer && raw >= 0
        simple || print(io, '(')
        show_labelled_quantum(io, degree, scope, all_systems)
        simple || print(io, ')')
    else
        print(io, degree)
    end
end

function show_labelled_quantum(io::IO, expr::CanonicalExpr, scope, all_systems; group_sum=true)
    atom = dirac_atom(expr)
    if atom !== nothing
        system = quantum_display_system(quantum_atom_system(expr), expr, scope, all_systems)
        show_plain_dirac(io, atom..., system === nothing ? nothing : display_space_label(system))
    elseif expr.method === identity
        value = only(expr.arguments)
        if value isa CanonicalLeaf
            physical = quantum_role_system(canonical_role(value))
            system = quantum_display_system(physical, expr, scope, all_systems)
            if system !== nothing
                if value.method in (zero, identitymap)
                    print(io, value.method === zero ? '0' : 'I')
                else
                    show(io, value)
                end
                print(io, '[', display_space_label(system), ']')
                return nothing
            end
        end
        if value isa Number && is_concrete_scalar(value)
            value = normalize_quantum_scalar(value)
        end
        value isa Complex && print(io, '(')
        show(io, value)
        value isa Complex && print(io, ')')
    elseif expr.method === (^)
        show_plain_quantum_power(io, expr.arguments..., scope, all_systems)
    elseif is_held_binding(expr.method)
        show_bound_expression_plain(io, expr.method, only(expr.arguments), scope, all_systems)
    elseif is_operator_function(expr.method)
        print(io, nameof(expr.method), '(')
        show_labelled_quantum(io, only(expr.arguments), scope, all_systems; group_sum=false)
        print(io, ')')
    elseif expr.method === adjoint
        operand = only(expr.arguments)
        grouped = operand.method in (*, ^)
        grouped && print(io, '(')
        show_labelled_quantum(io, operand, scope, all_systems)
        grouped && print(io, ')')
        print(io, '†')
    elseif expr.method === (-)
        print(io, '-')
        operand = only(expr.arguments)
        grouped = operand.method === (*) || plain_symbolic_sum(operand)
        grouped && print(io, '(')
        show_labelled_quantum(io, operand, scope, all_systems)
        grouped && print(io, ')')
    elseif expr.method === (*)
        indices = quantum_product_display_indices(expr.arguments)
        position = 1
        while position <= length(indices)
            index = indices[position]
            operand = expr.arguments[index]
            count = quantum_operator_run(expr.arguments, index)
            position == 1 || print(io, " * ")
            if count > 1
                show_plain_quantum_power(io, operand, count, scope, all_systems)
            else
                grouped = plain_symbolic_sum(operand)
                grouped && print(io, '(')
                show_labelled_quantum(io, operand, scope, all_systems)
                grouped && print(io, ')')
            end
            position += count
        end
    else
        group_sum && print(io, '(')
        for (index, operand) in pairs(expr.arguments)
            index == 1 || print(io, " + ")
            show_labelled_quantum(io, operand, scope, all_systems)
        end
        group_sum && print(io, ')')
    end
end

function has_named_display_system(expr)
    expr.algebra isa Union{CanonicalAlgebra,JointAlgebra} || return false
    for algebra in quantum_bindings(expr.algebra)
        quantum_instance_name(algebra) === nothing && continue
        any(isequal(algebra.space), canonical_expression_systems(expr)) && return true
    end
    return expr.method !== identity &&
           any(child -> child isa CanonicalExpr && has_named_display_system(child), expr.arguments)
end

function Base.show(io::IO, expr::CanonicalExpr)
    quantum_literal_scalar(expr) && return show(io, normalize_quantum_scalar(only(expr.arguments)))
    all_systems = requires_joint_path(expr)
    if all_systems || is_held_binding(expr.method) || has_named_display_system(expr) ||
       contains_operator_function(expr) || contains_display_operator_power(expr)
        return show_labelled_quantum(io, expr, expr.algebra, all_systems)
    end
    atom = dirac_atom(expr)
    atom !== nothing && atom[1] isa BasisKetLabel && return show_plain_dirac(io, atom...)
    return invoke(show, Tuple{IO,QExpr}, io, expr)
end
