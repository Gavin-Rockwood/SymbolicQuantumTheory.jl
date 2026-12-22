"""Generate the core map of a canonical quantum expression and diagram its path."""
diagram(expr::CanonicalExpr; relations::Relations=Relations(), options...) =
    diagram(generate_map(expr, relations); relations, options...)

structure_diagram(expr::CanonicalExpr; relations::Relations=Relations(), options...) =
    structure_diagram(generate_map(expr, relations); relations, options...)

function diagram_evaluated_basis_label(point::Point)
    map, argument = point.arguments
    is_scalar_unit(argument) || return nothing
    return map_basis_label(map)
end

function diagram_dirac(io, label, role, key=nothing)
    print(io, role isa KetRole ? raw"\lvert " : raw"\langle ")
    label isa Tuple ? diagram_join(io, label, ",") : diagram_tex(io, label)
    print(io, role isa KetRole ? raw"\rangle" : raw"\rvert")
end

function diagram_dirac(io, label::BasisKetLabel, role, key=nothing)
    show_dirac(io, label, dirac_kind(role))
    show_dirac_subscript(io, label, key, diagram_tex)
end

function diagram_plain_dirac(io, label, ket, key=nothing)
    print(io, ket ? "|" : "⟨")
    if label isa Tuple
        diagram_join(io, label, ",", diagram_plain)
    else
        diagram_plain(io, label)
    end
    print(io, ket ? "⟩" : "|")
end

diagram_plain_dirac(io, label::BasisKetLabel, ket, key=nothing) =
    show_plain_dirac(io, label, ket ? :ket : :bra, key; render_system=diagram_plain)

function render_dirac_label(io, ::typeof(diagram_tex), label, role, key=nothing)
    diagram_dirac(io, label, role, key)
end

function render_dirac_label(io, ::typeof(diagram_plain), label, role, key=nothing)
    diagram_plain_dirac(io, label, role isa KetRole, key)
end

function render_diagram_atom(io, render, map::CanonicalLeaf, space::Space{<:Union{KetRole,BraRole}})
    method = map.method
    if method === ket_from_vector
        label = first(map.arguments)
        if render === diagram_tex
            print(io, raw"\lvert ")
            diagram_tex(io, label)
            print(io, raw"\rangle")
        else
            diagram_plain_dirac(io, label, true)
        end
        return true
    end
    method in (identity, adjoint) || return false
    role = canonical_role(space)
    label = if method === identity
        only(map.arguments)
    elseif method === adjoint && role isa BraRole
        original = first(map.arguments)
        original.method in (identity, ket_from_vector) || return false
        only(original.arguments)
    else
        return false
    end
    render_dirac_label(io, render, label, role)
    return true
end

function render_diagram_atom(io, ::typeof(diagram_tex), point::Point, ::typeof(basis_vector))
    print(io, "e_{", point.arguments[2], '}')
    return true
end

function render_diagram_atom(io, render, point::Point, ::Space{KetRole})
    label = diagram_evaluated_basis_label(point)
    label === nothing && return false
    if render === diagram_tex
        show_dirac(io, label, :ket)
        show_dirac_subscript(io, label, nothing, diagram_tex)
    else
        diagram_plain_dirac(io, label, true)
    end
    return true
end

function render_diagram_factor(io, render, map::Map, space::Space{<:Union{KetRole,BraRole}}, key)
    label = map_basis_label(map)
    label === nothing && return false
    render_dirac_label(io, render, label, canonical_role(space), key)
    return true
end

function structure_point_label(io, point::Point, ::Space{KetRole})
    map, argument = point.arguments
    if map.method === identity && is_scalar_unit(argument)
        return diagram_plain_dirac(io, only(map.arguments), true)
    end
    return diagram_plain(io, point)
end

function render_diagram_atom(io, ::typeof(diagram_tex), map::CanonicalLeaf,
                             space::Space{<:Union{OperatorRole,RestrictedOperatorRole}})
    if map.method === identity
        label = only(map.arguments)
        label isa Union{Symbol,OperatorFamilyLabel} || return false
        print(io, latex_operator_label(label))
    elseif map.method === identitymap
        print(io, latex_operator_label(:id), "_{")
        diagram_tex(io, domain(map))
        print(io, '}')
    else
        return false
    end
    return true
end

function show_latex_atom(io::IO, atom::CanonicalAtom)
    render_diagram_atom(io, diagram_tex, atom, atom.space) && return
    print(io, latex_label(atom))
end
