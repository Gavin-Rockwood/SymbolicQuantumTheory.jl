function bound_display_names(io, names, free)
    occupied = Set{Symbol}(get(io, :bound_display_names, ()))
    union!(occupied, (Symbolics.getname(Symbolics.value(variable)) for variable in free))
    return map(names) do name
        candidate = name
        counter = 1
        while candidate in occupied
            candidate = Symbol(name, '_', counter)
            counter += 1
        end
        push!(occupied, candidate)
        return candidate
    end
end

bound_display_context(io, names) =
    IOContext(io, :bound_display_names => (get(io, :bound_display_names, ())..., names...))

function sum_display_data(io, sum)
    body = symbolic_sum_probe(sum.summand, sum.indices)
    domains = map(eachindex(sum.domains)) do index
        domain = sum.domains[index]
        return domain isa Function ? symbolic_sum_probe(domain, sum.indices[1:index-1]) : domain
    end
    free = collect_free_indices!(Set{Symbolics.Num}(), (body, domains), true)
    setdiff!(free, sum.indices)
    names = bound_display_names(io, sum.names, free)
    replacements = Dict(index => Symbolics.variable(name) for (index, name) in zip(sum.indices, names))
    return names, map(domain -> substitute_sum_scalars(domain, replacements), Tuple(domains)),
           substitute_sum_scalars(body, replacements)
end

function show_sum_domain(io, domain, name)
    show_latex_atom(io, domain)
end

show_sum_domain(io, domain::IntegerLattice, name) = print(io, domain.nonnegative ? raw"\mathbb{N}_0" : raw"\mathbb{Z}")
show_sum_domain(io, domain::Symbol, name) = print(io, latex_label(domain))

function show_sum_domain(io, domain::Tuple, name)
    print(io, raw"\{")
    for (index, label) in pairs(domain)
        index == 1 || print(io, ',')
        show_latex_atom(io, label)
    end
    print(io, raw"\}")
end

function show_sum_domain(io, domain::HalfIntegers, name)
    print(io, raw"\tfrac12\mathbb{Z}_{\geq ")
    show_latex_atom(io, domain.lower)
    print(io, '}')
end

function show_sum_domain(io, domain::FamilyRange, name)
    return show_sum_range(io, domain.lower, domain.step, domain.upper)
end

function show_sum_domain(io, domain::AbstractRange, name)
    isempty(domain) && return print(io, raw"\varnothing")
    return show_sum_range(io, first(domain), step(domain), last(domain))
end

function show_sum_range(io, lower, stride, upper)
    show_latex_atom(io, lower)
    print(io, ':')
    if !isone(stride)
        show_latex_atom(io, stride)
        print(io, ':')
    end
    show_latex_atom(io, upper)
end

show_sum_domain(io, ::Nothing, name) = print(io, raw"\mathcal{D}_{", latex_label(name), '}')
show_sum_domain(io, ::Union{AbstractVector,SubstitutedSumVector}, name) = show_sum_domain(io, nothing, name)

Base.show(io::IO, sum::BoundQuantumSum) = show_bound_sum_plain(io, sum)

show_sum_domain_plain(io, domain) = show(io, domain)
show_sum_domain_plain(io, domain::Symbol) = print(io, domain)
show_sum_domain_plain(io, domain::IntegerLattice) = print(io, domain.nonnegative ? "ℕ₀" : "ℤ")

function show_sum_domain_plain(io, domain::FamilyRange)
    show(io, domain.lower)
    print(io, ':')
    if !isone(domain.step)
        show(io, domain.step)
        print(io, ':')
    end
    show(io, domain.upper)
end

function show_bound_sum_plain(io::IO, sum::BoundQuantumSum)
    names, domains, body = sum_display_data(io, sum)
    print(io, "sum(")
    if body isa Union{CanonicalExpr,ScalarValue}
        show(bound_display_context(io, names), body)
    else
        print(io, "f(", join(names, ", "), ')')
    end
    print(io, " for ")
    for (index, (name, domain)) in enumerate(zip(names, domains))
        index == 1 || print(io, ", ")
        print(io, name, " in ")
        show_sum_domain_plain(io, domain)
    end
    print(io, ')')
end

function show_sum_indices_latex(io, names, domains)
    for (name, domain) in zip(names, domains)
        print(io, raw"\sum\limits_{", latex_label(name), raw"\,\in\,")
        show_sum_domain(io, domain, name)
        print(io, '}')
    end
end

function show_bound_sum_latex(io::IO, sum::BoundQuantumSum)
    names, domains, body = sum_display_data(io, sum)
    show_sum_indices_latex(io, names, domains)
    print(io, raw"\,")
    if body isa CanonicalExpr
        show_quantum_latex(bound_display_context(io, names), body)
    elseif body isa ScalarValue
        show_latex_atom(bound_display_context(io, names), body)
    else
        print(io, raw"f\left(", join(map(latex_label, names), ','), raw"\right)")
    end
    return nothing
end

function Base.show(io::IO, ::MIME"text/latex", sum::BoundQuantumSum)
    print(io, raw"$$")
    show_bound_sum_latex(io, sum)
    print(io, raw"$$")
end

show_latex_point(io, ::typeof(sum), value) = show_bound_sum_latex(io, only(value.arguments))
