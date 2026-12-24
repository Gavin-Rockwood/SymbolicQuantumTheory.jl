function bound_expression_display_data(io, held)
    free = collect_free_indices!(Set{Symbolics.Num}(), held, true)
    names = bound_display_names(io, (held.name,), free)
    variable = Symbolics.variable(only(names))
    body = substitute_sum_scalars(held.body, Dict(held.index => variable))
    return bound_display_context(io, names), variable, body
end

function show_bound_expression_plain(io, method, held, scope, all_systems)
    body_io, variable, body = bound_expression_display_data(io, held)
    print(io, nameof(method), '(')
    show_labelled_quantum(body_io, body, scope, all_systems; group_sum=false)
    if method === integral
        print(io, ", ", variable, ", ")
        show(io, held.domain)
    elseif method === propagator
        t0, t1, hbar = held.domain
        print(io, ", ")
        show(io, (t0, t1))
        print(io, "; time=", variable, ", hbar=")
        show(io, hbar)
    else
        print(io, " for ", variable, " in ")
        held.reversed && print(io, "reverse(")
        show_sum_domain_plain(io, held.domain)
        held.reversed && print(io, ')')
    end
    print(io, ')')
    method === propagator && held.reversed && print(io, '†')
end

function show_integral_limits_latex(io, lower, upper)
    print(io, raw"\int_{")
    show_latex_atom(io, lower)
    print(io, "}^{")
    show_latex_atom(io, upper)
    print(io, '}')
end

function show_time_differential_latex(io, time)
    print(io, raw"\,\mathrm{d}")
    show_latex_atom(io, time)
end

function show_propagator_latex(io, held, body_io, variable, body, context)
    lower, upper, hbar = held.domain
    held.reversed && print(io, raw"\left(")
    print(io, raw"\mathcal{T}\exp\left[-")
    if isequal(hbar, 1)
        print(io, raw"\mathrm{i}")
    else
        print(io, raw"\frac{\mathrm{i}}{")
        show_latex_atom(io, hbar)
        print(io, '}')
    end
    print(io, raw"\,")
    show_integral_limits_latex(io, lower, upper)
    print(io, raw"\,")
    show_quantum_latex(body_io, body, context)
    show_time_differential_latex(io, variable)
    print(io, raw"\right]")
    held.reversed && print(io, raw"\right)^{\dagger}")
end

function show_bound_expression_latex(io, method, held, context)
    body_io, variable, body = bound_expression_display_data(io, held)
    if method === integral
        show_integral_limits_latex(io, held.domain...)
    elseif method === propagator
        return show_propagator_latex(io, held, body_io, variable, body, context)
    else
        print(io, raw"\prod\limits_{")
        show_latex_atom(io, variable)
        print(io, raw"\,\in\,")
        show_product_domain_latex(io, held.domain, Symbolics.getname(Symbolics.value(variable)))
        print(io, held.reversed ? raw"}^{\leftarrow}" : raw"}^{\rightarrow}")
    end
    print(io, raw"\,")
    grouped = plain_symbolic_sum(body) || (method === prod &&
              (body.method === (*) || is_held_binding(body.method)))
    grouped && print(io, raw"\left(")
    show_quantum_latex(body_io, body, context)
    grouped && print(io, raw"\right)")
    method === integral && show_time_differential_latex(io, variable)
end

show_product_domain_latex(io, domain, name) = show_sum_domain(io, domain, name)

function show_product_domain_latex(io, domain::Tuple, name)
    print(io, '[')
    for (position, label) in pairs(domain)
        position == 1 || print(io, ", ")
        show_sum_domain(io, label, name)
    end
    print(io, ']')
end
