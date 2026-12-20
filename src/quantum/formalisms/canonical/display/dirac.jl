latex_label(label::BasisKetLabel) = latex_label(basis_indices(label))

show_latex_point(io, ::typeof(tr), value) = show_bound_sum_latex(io, value.arguments[2])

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

function show_dirac(io::IO, name, kind)
    label = latex_label(name)
    if kind === :ket
        print(io, raw"\lvert", label, raw"\rangle")
    elseif kind === :bra
        print(io, raw"\langle", label, raw"\rvert")
    else
        print(io, label)
    end
end

function map_basis_label(map::Map)
    role = canonical_role(map.space)
    role isa Union{KetRole,BraRole} || return nothing
    atom = map.method === adjoint ? first(map.arguments) : map
    atom isa Map && atom.method === identity && length(atom.arguments) == 1 || return nothing
    label = only(atom.arguments)
    return label isa BasisKetLabel ? label : nothing
end

function named_quantum_atom(expr::CanonicalExpr)
    expr.method === identity && length(expr.arguments) == 1 || return nothing
    atom = only(expr.arguments)
    atom isa Map || return nothing
    label = map_basis_label(atom)
    label === nothing || return label, canonical_role(atom.space)
    atom.method === identity && length(atom.arguments) == 1 || return nothing
    name = only(atom.arguments)
    role = canonical_role(atom.space)
    return name isa Symbol || (role isa KetRole && name isa Tuple) ? (name, role) : nothing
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

function quantum_atom_system(expr)
    named = named_quantum_atom(expr)
    if named === nothing && expr.method === adjoint
        named = named_quantum_atom(only(expr.arguments))
    end
    named === nothing && return nothing
    role = last(named)
    return role isa Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole} ? role.system : nothing
end

quantum_literal_scalar(expr::CanonicalExpr) =
    expr.method === identity && length(expr.arguments) == 1 && only(expr.arguments) isa Number

function quantum_product_factors(operands)
    scalars = filter(quantum_literal_scalar, operands)
    return isempty(scalars) ? operands : (scalars..., filter(!quantum_literal_scalar, operands)...)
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

function show_quantum_product(io::IO, operands, show_systems; positive=false)
    operands = quantum_product_factors(operands)
    if length(operands) > 1 && quantum_literal_scalar(first(operands)) &&
       !quantum_literal_scalar(operands[2])
        value = only(first(operands).arguments)
        if value isa Union{LatexRealScalar,LatexComplexScalar} &&
           (isone(value) || value == -1)
            !positive && value == -1 && print(io, '-')
            operands = Base.tail(operands)
            positive = false
        end
    end
    position = 1
    while position <= length(operands)
        operand = operands[position]
        if position > 1
            adjacent_scalars = quantum_literal_scalar(operands[position - 1]) && quantum_literal_scalar(operand)
            print(io, adjacent_scalars ? raw" \cdot " : raw"\,")
        end
        left = dirac_atom(operand)
        right = position < length(operands) ? dirac_atom(operands[position + 1]) : nothing
        if !show_systems && left !== nothing && left[2] === :bra && right !== nothing &&
           right[2] === :ket && same_dirac_family(left[1], right[1])
            print(io, raw"\langle", latex_label(left[1]), raw"\mid", latex_label(right[1]), raw"\rangle")
            show_dirac_subscript(io, left[1], nothing, show_latex_system)
            position += 2
        elseif quantum_literal_scalar(operand)
            value = only(operand.arguments)
            show_latex_factor(io, positive && position == 1 ? latex_magnitude(value) : value;
                              leading=position == 1)
            position += 1
        else
            show_quantum_latex(io, operand, show_systems)
            position += 1
        end
    end
end

show_latex_system(io, system) = print(io, latex_label(Symbol(display_space_label(system))))

function show_quantum_latex(io::IO, expr::CanonicalExpr, show_systems=requires_joint_path(expr);
                            positive=false)
    atom = dirac_atom(expr)
    if atom !== nothing
        system = show_systems ? quantum_atom_system(expr) : nothing
        grouped = system !== nothing && atom[2] === :ordinary
        grouped && print(io, '{')
        show_dirac(io, atom...)
        grouped && print(io, '}')
        show_dirac_subscript(io, atom[1], system, show_latex_system)
    elseif expr.method === identity && length(expr.arguments) == 1
        value = only(expr.arguments)
        if value isa Map && value.method === ptrace
            show_latex_partial_trace(io, value)
        elseif value isa Map && value.method in (zero, identitymap)
            print(io, value.method === zero ? "0" : raw"\mathrm{I}")
            if show_systems
                role = canonical_role(value.space)
                role isa Union{KetRole,BraRole,OperatorRole,RestrictedOperatorRole} &&
                    show_dirac_subscript(io, nothing, role.system, show_latex_system)
            end
        else
            show_latex_atom(io, positive ? latex_magnitude(value) : value)
        end
    elseif expr.method === adjoint && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        print(io, raw"\left(")
        show_quantum_latex(io, only(expr.arguments), show_systems)
        print(io, raw"\right)^{\dagger}")
    elseif expr.method in (+, *) && all(value -> value isa CanonicalExpr, expr.arguments)
        if expr.method === (*)
            show_quantum_product(io, expr.arguments, show_systems; positive)
        else
            print(io, raw"\left(")
            for (index, operand) in pairs(expr.arguments)
                negative = quantum_term_negative(operand)
                print(io, index == 1 ? (negative ? "-" : "") : (negative ? " - " : " + "))
                show_quantum_latex(io, operand, show_systems; positive=negative)
            end
            print(io, raw"\right)")
        end
    elseif expr.method === (-) && length(expr.arguments) == 1 && only(expr.arguments) isa CanonicalExpr
        operand = only(expr.arguments)
        positive || print(io, '-')
        grouped = quantum_term_negative(operand) ||
                  (quantum_literal_scalar(operand) && latex_scalar_sum(only(operand.arguments)))
        grouped && print(io, raw"\left(")
        show_quantum_latex(io, operand, show_systems)
        grouped && print(io, raw"\right)")
    else
        show_latex_atom(io, expr)
    end
end

function Base.show(io::IO, ::MIME"text/latex", expr::CanonicalExpr)
    print(io, raw"$$")
    show_quantum_latex(io, expr)
    print(io, raw"$$")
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

function show_joint_quantum(io::IO, expr::CanonicalExpr)
    atom = dirac_atom(expr)
    if atom !== nothing
        system = quantum_atom_system(expr)
        show_plain_dirac(io, atom..., system === nothing ? nothing : display_space_label(system))
    elseif expr.method === identity
        value = only(expr.arguments)
        if value isa Number && is_concrete_scalar(value)
            value = normalize_quantum_scalar(value)
        end
        value isa Complex && print(io, '(')
        show(io, value)
        value isa Complex && print(io, ')')
    elseif expr.method === adjoint
        operand = only(expr.arguments)
        product = operand.method === (*)
        product && print(io, '(')
        show_joint_quantum(io, operand)
        product && print(io, ')')
        print(io, '†')
    elseif expr.method === (-)
        print(io, '-')
        show_joint_quantum(io, only(expr.arguments))
    elseif expr.method === (*)
        for (index, operand) in pairs(quantum_product_factors(expr.arguments))
            index == 1 || print(io, " * ")
            show_joint_quantum(io, operand)
        end
    else
        print(io, '(')
        for (index, operand) in pairs(expr.arguments)
            index == 1 || print(io, " + ")
            show_joint_quantum(io, operand)
        end
        print(io, ')')
    end
end

function Base.show(io::IO, expr::CanonicalExpr)
    quantum_literal_scalar(expr) && return show(io, normalize_quantum_scalar(only(expr.arguments)))
    requires_joint_path(expr) && return show_joint_quantum(io, expr)
    atom = dirac_atom(expr)
    atom !== nothing && atom[1] isa BasisKetLabel && return show_plain_dirac(io, atom...)
    return invoke(show, Tuple{IO,QExpr}, io, expr)
end
