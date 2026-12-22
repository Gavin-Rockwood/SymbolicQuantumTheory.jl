diagram_label_context(value) = nothing
diagram_label_context(map::Map) = map.space

function diagram_label_context(point::Point)
    if point.method === evaluate
        map = first(point.arguments)
        map isa Map && return map.space
    end
    return point.method
end

# A specialized renderer returns true once it has written the full label.
render_diagram_atom(io, render, value, context) = false
render_diagram_factor(io, render, value, context, key) = false

# All diagram cells use math mode. Escape names before placing them in text.
diagram_tex(io::IO, value) = print(io, raw"\text{", latex_text(value), '}')
diagram_tex(io::IO, value::Number) = show_latex_atom(io, value)
diagram_tex(io::IO, value::Symbolics.Num) = print(io, raw"\text{", latex_text(value), '}')
diagram_tex(io::IO, name::Symbol) = print(io, latex_label(name))

function diagram_tex(io::IO, pairing::InnerProductStructure)
    diagram_operator(io, :inner, true)
    print(io, "_{")
    diagram_tex(io, pairing.label)
    print(io, '}')
end

function diagram_join(io, values, separator, render=diagram_tex)
    for (i, value) in enumerate(values)
        i == 1 || print(io, separator)
        render(io, value)
    end
end

function diagram_tex(io::IO, values::Tuple)
    print(io, raw"\left(")
    diagram_join(io, values, ",")
    print(io, raw"\right)")
end

function diagram_factor_key(key, value)
    if value isa Map && key isa Space &&
       (isequal(key, domain(value)) || isequal(key, codomain(value))) && diagram_hilbert(key)
        name = display_space_label(key)
        name isa Symbol && return name
    end
    return key
end

diagram_redundant_key(key, value) = isequal(key, value) ||
    (value isa Map && value.method === identitymap && isequal(key, domain(value)))

function diagram_tensor_factor(io, entry::Pair)
    key, value = entry
    if diagram_redundant_key(key, value)
        diagram_tex(io, value)
        return
    end
    key = diagram_factor_key(key, value)
    render_diagram_factor(io, diagram_tex, value, diagram_label_context(value), key) && return
    print(io, '{')
    diagram_tex(io, value)
    print(io, "}_{")
    diagram_tex(io, key)
    print(io, '}')
end

diagram_named_vector(space) = space isa Space && space.method === Space &&
    space.underlying isa Space && space.underlying.method === identity &&
    isempty(pairing_choices(space)) && !isempty(vector_structures(space)) &&
    display_space_label(space) isa Symbol

diagram_vector_letter(name) = occursin(r"^[A-Z]$", string(name))

function diagram_tex(io::IO, space::Space)
    if isequal(space, ComplexField())
        print(io, raw"\mathbb{C}")
    elseif isequal(space, RealField())
        print(io, raw"\mathbb{R}")
    elseif space.method === dense_domain
        print(io, raw"\mathcal{D}_{")
        diagram_tex(io, last(space.arguments))
        print(io, '}')
    elseif space.method === adjoint_domain
        print(io, raw"\mathcal{D}_{")
        diagram_tex(io, first(space.arguments))
        print(io, raw"^{\dagger}}")
    elseif diagram_hilbert(space) && display_space_label(space) isa Symbol
        print(io, raw"\mathcal{H}_{")
        label = display_space_label(space)
        diagram_tex(io, label)
        print(io, '}')
    elseif diagram_named_vector(space)
        name = display_space_label(space)
        letter = diagram_vector_letter(name)
        letter || print(io, "V_{")
        diagram_tex(io, name)
        letter || print(io, '}')
    elseif space.method === identity
        diagram_tex(io, only(space.arguments))
    elseif is_tensor_space(space)
        render = is_indexed_tensor(space) ? diagram_tensor_factor : diagram_tex
        diagram_join(io, tensor_factors(space), raw"\otimes ", render)
    elseif space.method === pullback
        f, g = space.arguments
        diagram_tex(io, domain(f))
        print(io, raw"\times_{")
        diagram_tex(io, codomain(f))
        print(io, '}')
        diagram_tex(io, domain(g))
    elseif is_product_space(space)
        diagram_join(io, product_factors(space), raw"\times ")
    elseif space.underlying isa AbstractSpace
        diagram_tex(io, space.underlying)
    else
        print(io, raw"\text{", latex_text(space), '}')
    end
end

function diagram_evaluation(io, value)
    map, argument = value.arguments
    diagram_tex(io, map)
    print(io, raw"\left(")
    diagram_tex(io, argument)
    print(io, raw"\right)")
end

function diagram_tex(io::IO, point::Point)
    render_diagram_atom(io, diagram_tex, point, diagram_label_context(point)) && return
    if point.method in (identity, concrete_point)
        diagram_tex(io, only(point.arguments))
    elseif point.method === evaluate
        diagram_evaluation(io, point)
    elseif point.method === tr
        show_latex_atom(io, point)
    elseif point.method === indexed_tensor
        diagram_join(io, tensor_factors(point), raw"\otimes ", diagram_tensor_factor)
    elseif point.method === tensor
        diagram_join(io, tensor_factors(point), raw"\otimes ")
    elseif point.method === zero
        print(io, '0')
    elseif point.method === productpoint
        diagram_tex(io, point.arguments)
    elseif point.method === pullback_point
        diagram_tex(io, Base.tail(point.arguments))
    elseif point.method in ((+), (-), (*))
        diagram_arithmetic(io, point)
    else
        print(io, raw"\text{", latex_text(point), '}')
    end
end

function show_latex_point(io, ::typeof(tr), point)
    print(io, raw"\operatorname{tr}\left(")
    diagram_tex(io, first(point.arguments))
    print(io, raw"\right)")
end

function diagram_arithmetic(io, value)
    method = value.method
    if method === (-)
        print(io, '-')
        operand = only(value.arguments)
        if operand isa Union{LatexRealScalar,LatexComplexScalar}
            show_latex_factor(io, operand; leading=false)
        else
            diagram_tex(io, operand)
        end
    else
        args = method === (*) ? value.arguments[1:2] : value.arguments
        print(io, raw"\left(")
        if method === (*) && first(args) isa Union{LatexRealScalar,LatexComplexScalar}
            show_latex_factor(io, first(args))
            print(io, raw"\,")
            diagram_tex(io, last(args))
        else
            diagram_join(io, args, method === (+) ? " + " : raw"\,")
        end
        print(io, raw"\right)")
    end
end

function diagram_tex(io::IO, map::Map)
    render_diagram_atom(io, diagram_tex, map, map.space) && return
    method = map.method
    if method === identity
        diagram_tex(io, only(map.arguments))
    elseif method === identitymap
        print(io, raw"\mathrm{id}_{")
        diagram_tex(io, domain(map))
        print(io, '}')
    elseif method === pullback_projection || method === projection
        print(io, method === pullback_projection ? "p_{" : raw"\pi_{")
        position = last(map.arguments)
        diagram_tex(io, position isa Tuple && length(position) == 1 ? only(position) : position)
        print(io, '}')
    elseif method === addition || method === scalar_multiplication || method === inner_product
        diagram_operator(io, method === addition ? :add : method === scalar_multiplication ? :scale : :inner, true)
    elseif method === (×)
        diagram_join(io, map.arguments, raw"\times ")
    elseif method === (∘)
        diagram_join(io, map.arguments, raw"\circ ", diagram_tex_composition_factor)
    elseif is_tensor_map(map) || is_tensor_unit_map(map)
        entries = tensor_factors(map)
        render = first(entries) isa Pair ? diagram_tensor_factor : diagram_tex
        diagram_join(io, entries, raw"\otimes ", render)
    elseif method === adjoint
        print(io, '{')
        diagram_tex(io, first(map.arguments))
        print(io, raw"}^{\dagger}")
    elseif method === core_partial_trace
        operand, selection, _ = map.arguments
        print(io, raw"\operatorname{Tr}_{")
        diagram_join(io, selection.keys, ",")
        print(io, raw"}\left(")
        diagram_tex(io, operand)
        print(io, raw"\right)")
    elseif method === concrete_map
        name = nameof(only(map.arguments))
        startswith(string(name), "#") ? print(io, raw"\varphi") : diagram_tex(io, name)
    elseif method === evaluate
        diagram_evaluation(io, map)
    elseif method in ((+), (-), (*))
        diagram_arithmetic(io, map)
    elseif method === zero
        print(io, '0')
    else
        print(io, raw"\text{", latex_text(map), '}')
    end
end

function diagram_tex_row(io, path)
    diagram_tex(io, domain(first(path)))
    for map in path
        print(io, raw" & \xrightarrow{")
        diagram_tex(io, map)
        print(io, "} & ")
        diagram_tex(io, codomain(map))
    end
end

function diagram_tex_points(io, points)
    diagram_join(io, points, raw" & \mapsto & ")
end

function diagram_down_arrow(io, map)
    print(io, raw"\phantom{\scriptstyle\,")
    diagram_tex(io, map)
    print(io, raw"}\Big\downarrow{\scriptstyle\,")
    diagram_tex(io, map)
    print(io, '}')
end

function diagram_tex_square(io, first_path, second_path)
    print(io, raw"\begin{array}{ccc}")
    diagram_tex_row(io, first_path[1:1])
    print(io, raw" \\ ")
    diagram_down_arrow(io, first(second_path))
    print(io, " & & ")
    diagram_down_arrow(io, last(first_path))
    print(io, raw" \\ ")
    diagram_tex_row(io, second_path[2:2])
    print(io, raw"\end{array}")
end

function diagram_tex_composition_factor(io, map::Map)
    product = map.method === (×)
    product && print(io, raw"\left(")
    diagram_tex(io, map)
    product && print(io, raw"\right)")
end

function diagram_tex_caption(io, paths, status)
    print(io, raw" \\[4pt] ")
    diagram_join(io, reverse(first(paths)), raw"\circ ", diagram_tex_composition_factor)
    print(io, status === :open ? raw" \overset{?}{=} " :
              status === :contradicted ? raw" \ne " : " = ")
    diagram_join(io, reverse(last(paths)), raw"\circ ", diagram_tex_composition_factor)
    print(io, raw"\quad\text{", status, '}')
end

function diagram_tex_paths(io, paths, points)
    width = 2 * maximum(length, paths) + 1
    print(io, raw"\begin{array}{", repeat("c", width), '}')
    for (index, path) in enumerate(paths)
        index == 1 || print(io, raw" \\ ")
        diagram_tex_row(io, path)
    end
    if !isempty(points)
        print(io, raw" \\ ")
        diagram_tex_points(io, points)
    end
    print(io, raw"\end{array}")
end

function diagram_tex_parallel(io, paths)
    print(io, raw"\begin{array}{ccc}")
    for (index, path) in enumerate(paths)
        index == 1 || print(io, raw" \\ ")
        diagram_tex(io, domain(first(path)))
        print(io, " & ")
        for (i, map) in enumerate(path)
            print(io, raw"\xrightarrow{")
            diagram_tex(io, map)
            print(io, '}')
            i == length(path) || diagram_tex(io, codomain(map))
        end
        print(io, " & ")
        diagram_tex(io, codomain(last(path)))
    end
    print(io, raw"\end{array}")
end

function Base.show(io::IO, ::MIME"text/latex", value::MapDiagram)
    print(io, raw"$$")
    comparing = value.status !== :none
    has_rows = comparing || !isempty(value.details)
    has_rows && print(io, raw"\begin{array}{c}")
    if comparing && all(path -> length(path) == 2, value.paths)
        diagram_tex_square(io, value.paths...)
    elseif comparing
        diagram_tex_parallel(io, value.paths)
    else
        diagram_tex_paths(io, value.paths, value.points)
    end
    if comparing
        diagram_tex_caption(io, value.paths, value.status)
    end
    for line in diagram_detail_lines(value)
        print(io, raw" \\ ", line)
    end
    has_rows && print(io, raw"\end{array}")
    print(io, raw"$$")
end

function Base.show(io::IO, ::MIME"text/latex", map::Map)
    print(io, raw"$$")
    diagram_tex(io, map)
    print(io, raw"\colon ")
    diagram_tex(io, domain(map))
    print(io, raw"\longrightarrow ")
    diagram_tex(io, codomain(map))
    print(io, raw"$$")
end

diagram_plain(io, value) = show(io, value)
diagram_plain(io, name::Symbol) = print(io, name)
diagram_plain(io, pairing::InnerProductStructure) = print(io, "⟨·,·⟩[", pairing.label, ']')

function diagram_plain(io, entry::Pair)
    key, factor = entry
    if diagram_redundant_key(key, factor)
        return diagram_plain(io, factor)
    end
    key = diagram_factor_key(key, factor)
    render_diagram_factor(io, diagram_plain, factor, diagram_label_context(factor), key) && return
    diagram_plain(io, factor)
    print(io, '[')
    diagram_plain(io, key)
    print(io, ']')
end

function diagram_plain(io, point::Point)
    render_diagram_atom(io, diagram_plain, point, diagram_label_context(point)) || show(io, point)
    return nothing
end

function diagram_plain(io, space::Space)
    if diagram_hilbert(space) && display_space_label(space) isa Symbol &&
       native_field_kind(space) === nothing
        print(io, "ℋ[", display_space_label(space), ']')
    elseif diagram_named_vector(space)
        name = display_space_label(space)
        diagram_vector_letter(name) ? print(io, name) : print(io, "V[", name, ']')
    elseif is_product_space(space)
        diagram_join(io, product_factors(space), " × ", diagram_plain)
    elseif is_tensor_space(space)
        diagram_join(io, tensor_factors(space), " ⊗ ", diagram_plain)
    else
        show(io, space)
    end
end

function diagram_plain(io, space::Space{PullbackSpace})
    f, g = space.arguments
    diagram_plain(io, domain(f))
    print(io, " ×_")
    diagram_plain(io, codomain(f))
    print(io, ' ')
    diagram_plain(io, domain(g))
end

function diagram_plain(io, map::Map)
    render_diagram_atom(io, diagram_plain, map, map.space) && return
    method = map.method
    if method === pullback_projection
        print(io, "p", last(map.arguments))
    elseif method === identitymap
        print(io, "id(")
        diagram_plain(io, domain(map))
        print(io, ')')
    elseif method in ((×), (∘), (+), (*))
        separator = method === (×) ? " × " : method === (∘) ? " ∘ " :
                    method === (+) ? " + " : " · "
        args = method === (*) ? map.arguments[1:2] : map.arguments
        print(io, '(')
        diagram_join(io, args, separator, diagram_plain)
        print(io, ')')
    elseif method === (-)
        print(io, '-')
        diagram_plain(io, only(map.arguments))
    elseif method === adjoint
        original = first(map.arguments)
        tensor = is_tensor_map(original) || is_tensor_unit_map(original)
        tensor && print(io, '(')
        diagram_plain(io, original)
        tensor && print(io, ')')
        print(io, '†')
    elseif is_tensor_map(map) || is_tensor_unit_map(map)
        diagram_join(io, tensor_factors(map), " ⊗ ", diagram_plain)
    elseif method === addition || method === scalar_multiplication
        diagram_operator(io, method === addition ? :add : :scale, false)
    else
        show(io, map)
    end
end

function Base.show(io::IO, value::MapDiagram)
    for (index, path) in enumerate(value.paths)
        index == 1 || print(io, '\n')
        diagram_plain(io, domain(first(path)))
        for map in path
            print(io, " ─")
            diagram_plain(io, map)
            print(io, "→ ")
            diagram_plain(io, codomain(map))
        end
    end
    if !isempty(value.points)
        print(io, '\n')
        diagram_join(io, value.points, " ↦ ", diagram_plain)
    end
    if value.status !== :none
        print(io, '\n')
        diagram_join(io, reverse(first(value.paths)), " ∘ ", diagram_plain)
        print(io, value.status === :open ? " ?= " :
                  value.status === :contradicted ? " ≠ " : " = ")
        diagram_join(io, reverse(last(value.paths)), " ∘ ", diagram_plain)
        print(io, " (", value.status, ')')
    end
    for fact in value.details
        print(io, '\n')
        diagram_detail(io, fact, false)
    end
end

Base.show(io::IO, ::MIME"text/plain", value::MapDiagram) = show(io, value)

diagram_operator(io, name, rich) = print(io, if name === :add
    "+"
elseif name === :scale
    rich ? raw"\mu" : "μ"
elseif name === :inner
    rich ? raw"\langle\cdot,\cdot\rangle" : "⟨·,·⟩"
else
    "0"
end)

function diagram_function_type(io, space, rich)
    render = rich ? diagram_tex : diagram_plain
    data = function_structure(space)
    hom = hom_data(data)
    endomorphism = hom !== nothing && isequal(domain(space), codomain(space))
    name = data isa BoundedHomSpace ? :BoundedHom : hom === nothing ? :Maps :
           endomorphism ? :End : :Hom
    if hom === nothing && space.method !== Maps && !(data isa MapSpace)
        name = nameof(typeof(data))
    end
    print(io, rich ? raw"\operatorname{" * latex_text(name) * "}" : string(name))
    if hom !== nothing
        print(io, rich ? "_{" : "[")
        render(io, hom.field)
        print(io, rich ? '}' : ']')
    end
    print(io, '(')
    render(io, domain(space))
    if name !== :End
        print(io, ',')
        render(io, codomain(space))
    end
    print(io, ')')
end

function diagram_property(io, property::Property, rich)
    render = rich ? diagram_tex : diagram_plain
    name = property.predicate === :finite_dimensional ? :FiniteDimensional :
           property.predicate === :self_adjoint ? :SelfAdjoint :
           property.predicate === :orthogonal_projection ? :OrthogonalProjection :
           titlecase(string(property.predicate))
    print(io, rich ? raw"\text{" * latex_text(name) * "}" : string(name))
    if !isempty(property.parameters)
        print(io, '(')
        diagram_join(io, property.parameters, ", ", render)
        print(io, ')')
    end
end

function diagram_detail(io, fact, rich)
    render = rich ? diagram_tex : diagram_plain
    kind, value, rest... = fact
    if kind === :operation
        sources, target = rest
        diagram_operator(io, value, rich)
        if isempty(sources)
            print(io, rich ? raw"\in " : " ∈ ")
        else
            print(io, rich ? raw"\colon " : " : ")
            diagram_join(io, sources, rich ? raw"\times " : " × ", render)
            print(io, rich ? raw"\longrightarrow " : " → ")
        end
        render(io, target)
        return
    elseif kind === :condition
        print(io, only(rest) === Contradicted ?
              (rich ? raw"\text{contradicted requirement }" : "contradicted requirement ") :
              (rich ? raw"\text{requires }" : "requires "))
        render(io, value.subject)
        print(io, rich ? raw"\colon " : " : ")
        diagram_property(io, value.property, rich)
        return
    end
    render(io, value)
    if kind === :maptype
        print(io, rich ? raw"\in " : " ∈ ")
        diagram_function_type(io, only(rest), rich)
        return
    elseif kind === :carrier && diagram_layer(io, value, only(rest), rich)
        return
    end
    print(io, rich ? raw"\colon\;" : " : ")
    if kind === :property
        diagram_property(io, only(rest), rich)
    elseif kind === :complete
        if rich
            print(io, raw"\text{complete in the induced metric}")
            render(io, (only(rest).label,))
        else
            print(io, "complete in the induced metric (", only(rest).label, ')')
        end
    else
        label = kind === :carrier ? "carrier" : kind === :field ? "scalar field" :
                kind === :restriction ? "restricted domain in" : "factors"
        print(io, rich ? raw"\text{" * label * " }" : label * " ")
        target = only(rest)
        if kind === :carrier && target isa Space && target.method === identity
            print(io, rich ? raw"X_{" : "X[")
            render(io, only(target.arguments))
            print(io, rich ? '}' : ']')
        else
            render(io, target)
        end
    end
end

function diagram_layer(io, space, carrier, rich)
    render = rich ? diagram_tex : diagram_plain
    if diagram_named_vector(carrier) && length(pairing_choices(space)) == 1
        print(io, " = (")
        render(io, carrier)
        print(io, ", ")
        diagram_operator(io, :inner, rich)
        print(io, ')')
        return true
    elseif diagram_named_vector(space) && length(vector_structures(space)) == 1
        print(io, rich ? " = (X_{" : " = (X[")
        render(io, only(carrier.arguments))
        print(io, rich ? "}, +, " : "], +, ")
        diagram_operator(io, :scale, rich)
        print(io, ", 0)")
        return true
    end
    return false
end

"""Return escaped math-mode fragments for diagram detail rows."""
diagram_detail_lines(value::MapDiagram)::Vector{String} =
    [sprint(diagram_detail, fact, true) for fact in value.details]
