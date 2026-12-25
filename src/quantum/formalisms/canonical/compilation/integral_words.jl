# Each term in a scalar integrand has a weight outside all active binders,
# one real kernel factor per active binder, and a product of moving children.
struct IntegralWordTerm
    weight::Number
    factors::Tuple
    children::Tuple
end

function charge_integral_words!(work, count)
    count <= work.remaining || throw(ArgumentError("ordered integral expansion exceeds max_terms"))
    work.remaining -= count
end

mutable struct IntegralWordExtraction
    time::Symbolics.Num
    slots::Dict{Tuple,Symbolics.Num}
    words::Vector{NamedTuple}
    node_ids::Dict{Tuple{Number,Tuple},Int}
    nodes::Vector{ScalarIntegralNode{Number}}
    remaining::Int
end

function integral_word_node!(work, kernel, children)
    ordered = length(children) <= 1 ? children : Tuple(sort!(collect(Int, children)))
    return get!(work.node_ids, (kernel, ordered)) do
        push!(work.nodes, ScalarIntegralNode{Number}(kernel, ordered))
        length(work.nodes)
    end
end

function linear_integral_kernels(nodes, root)
    kernels = Number[]
    while true
        node = nodes[root]
        push!(kernels, node.kernel)
        isempty(node.children) && return Tuple(kernels)
        length(node.children) == 1 || return nothing
        root = only(node.children)
    end
end

function integral_word_slot!(work, lower, upper, root)
    return get!(work.slots, (lower, upper, root)) do
        charge_integral_words!(work, 1)
        slot = Symbolics.variable(gensym(:integral_slot))
        kernels = linear_integral_kernels(work.nodes, root)
        push!(work.words, (; slot, lower, upper, root, kernels))
        return slot
    end
end

function multiply_integral_word_terms(left, right, source, work)
    (isempty(left) || isempty(right)) && return IntegralWordTerm[]
    length(left) <= div(max(1, work.remaining), length(right)) ||
        throw(ArgumentError("ordered integral expansion exceeds max_terms"))
    count = length(left) * length(right)
    count > 1 && charge_integral_words!(work, count)
    result = IntegralWordTerm[]
    sizehint!(result, count)
    for a in left, b in right
        if !isempty(a.children) && !isempty(b.children)
            charge_integral_words!(work, length(a.children) + length(b.children))
        end
        weight = contraction_arithmetic(*, a.weight, b.weight)
        weight === nothing && throw(ArgumentError("nonfinite scalar weight in $source"))
        push!(result, IntegralWordTerm(weight, map(*, a.factors, b.factors),
                                       (a.children..., b.children...)))
    end
    return result
end

function integral_word_sum(arguments, frames, work)
    terms = IntegralWordTerm[]
    for argument in arguments
        branch = integral_word_terms(argument, frames, work)
        isempty(terms) || charge_integral_words!(work, length(branch))
        append!(terms, branch)
    end
    return terms
end

function integral_word_product(arguments, source, frames, work)
    terms = integral_word_terms(first(arguments), frames, work)
    for argument in Base.tail(arguments)
        terms = multiply_integral_word_terms(terms, integral_word_terms(argument, frames, work), source, work)
    end
    return terms
end

function integral_word_terms(value::Real, frames, work)
    compilation_scalar_syntax(value) || throw(ArgumentError("unsupported scalar integral kernel $value"))
    variables = collect_free_indices!(Set{Symbolics.Num}(), value, true)
    depths = findall(frame -> frame.index in variables, frames)
    unit = ntuple(_ -> 1, length(frames))
    isempty(depths) && return [IntegralWordTerm(value, unit, ())]

    if value isa Symbolics.Num
        raw = scalar_raw(value)
        if SymbolicUtils.iscall(raw)
            method = SymbolicUtils.operation(raw)
            arguments = Tuple(map(Symbolics.wrap, SymbolicUtils.arguments(raw)))
            method === (*) && return integral_word_product(arguments, value, frames, work)
            if method === (+)
                terms = integral_word_sum(arguments, frames, work)
                # Keep a local additive waveform together when its summands
                # export only numerical weights, such as an offset Gaussian.
                if length(depths) == 1 && all(term -> scalar_raw(term.weight) isa Real, terms)
                    depth = only(depths)
                    kernel = sum(term -> term.weight * term.factors[depth], terms)
                    return [IntegralWordTerm(1, Base.setindex(unit, kernel, depth), ())]
                end
                return terms
            elseif method === (/) && !any(frame -> binding_occurs(frame.index, last(arguments)), frames)
                numerator, denominator = arguments
                return [IntegralWordTerm(term.weight / denominator, term.factors, term.children)
                        for term in integral_word_terms(numerator, frames, work)]
            end
        end
    end

    length(depths) == 1 || throw(ArgumentError("coupled scalar integral kernel $value"))
    depth = only(depths)
    kernel = substitute_compilation_coefficient(value, Dict(frames[depth].index => work.time); fold=Val(false))
    return [IntegralWordTerm(1, Base.setindex(unit, kernel, depth), ())]
end

function integral_word_terms(value::Complex, frames, work)
    terms = is_additive_zero(real(value)) ? IntegralWordTerm[] : integral_word_terms(real(value), frames, work)
    is_additive_zero(imag(value)) && return terms
    imaginary = integral_word_terms(imag(value), frames, work)
    isempty(terms) || charge_integral_words!(work, length(imaginary))
    append!(terms, (IntegralWordTerm(im * term.weight, term.factors, term.children) for term in imaginary))
    return terms
end

integral_word_terms(value, frames, work) = throw(ArgumentError("unsupported scalar integral kernel $value"))

function integral_word_terms(expr::CanonicalExpr, frames, work)
    method = expr.method
    method === integral && return extract_integral_word(expr, frames, work)
    is_held_binding(method) && throw(ArgumentError("unsupported held expression $expr"))
    isempty(canonical_expression_systems(expr)) ||
        throw(ArgumentError("time-dependent or restricted operator in integral: $expr"))
    method === identity && return integral_word_terms(only(expr.arguments), frames, work)
    method === (+) && return integral_word_sum(expr.arguments, frames, work)
    method === (*) && return integral_word_product(expr.arguments, expr, frames, work)
    if method in ((-), adjoint, conj)
        weight = method === (-) ? (-) : conj
        return [IntegralWordTerm(weight(term.weight), term.factors, term.children)
                for term in integral_word_terms(only(expr.arguments), frames, work)]
    end
    contains_held_binding(expr) && throw(ArgumentError("unsupported operation on an ordered integral: $expr"))
    value = evaluate_joint_scalar_expression(expr, Relations())
    value isa Number || throw(ArgumentError("unsupported scalar integral kernel $expr"))
    return integral_word_terms(value, frames, work)
end

function extract_integral_word(expr, frames, work)
    (; body, index, domain) = only(expr.arguments)
    lower, upper = domain
    moving = !isempty(frames) && isequal(upper, last(frames).index)
    if !(lower isa Real && compilation_scalar_syntax(lower) &&
         !any(frame -> binding_occurs(frame.index, lower), frames) &&
         (moving ? isequal(lower, last(frames).lower) :
          upper isa Real && compilation_scalar_syntax(upper) &&
          !any(frame -> binding_occurs(frame.index, upper), frames)))
        throw(ArgumentError("unsupported ordered integral bounds in $expr"))
    end

    terms = integral_word_terms(body, (frames..., (; index, lower)), work)
    result = IntegralWordTerm[]
    for term in terms
        is_additive_zero(term.weight) && continue
        root = integral_word_node!(work, last(term.factors), term.children)
        outer = Base.front(term.factors)
        if moving
            push!(result, IntegralWordTerm(term.weight, outer, (root,)))
        else
            slot = integral_word_slot!(work, lower, upper, root)
            push!(result, IntegralWordTerm(term.weight * slot, outer, ()))
        end
    end
    return result
end

function replace_integral_words(expr::CanonicalExpr, work)
    if expr.method === integral
        terms = extract_integral_word(expr, (), work)
        coefficient = sum(term -> term.weight, terms; init=0)
        return retain_joint_scope(CanonicalExpr(basis_literal(coefficient)), expr.algebra)
    end
    is_held_binding(expr.method) && throw(ArgumentError("unsupported held expression $expr"))
    if expr.method === identity
        only(expr.arguments) isa BoundQuantumSum && throw(ArgumentError("unsupported held sum $expr"))
        return expr
    end
    children = map(expr.arguments) do argument
        argument isa CanonicalExpr ? replace_integral_words(argument, work) : argument
    end
    children === expr.arguments && return expr
    return CanonicalExpr(expr.method, children, expr.algebra)
end

function integral_words(expr::CanonicalExpr; max_terms=4096)
    relations = Relations()
    isempty(joint_domain_conditions(expr, relations)) ||
        throw(ArgumentError("resolve expression domain conditions before compiling ordered integrals"))
    factored = factor_integrals(expr, relations; max_terms)
    time = Symbolics.variable(gensym(:integral_time))
    work = IntegralWordExtraction(time, Dict{Tuple,Symbolics.Num}(), NamedTuple[],
                                  Dict{Tuple{Number,Tuple},Int}(), ScalarIntegralNode{Number}[],
                                  Int(max_terms))
    expression = replace_integral_words(factored, work)
    same_joint_endpoints(expr, expression) && isempty(joint_domain_conditions(expression, relations)) ||
        throw(ArgumentError("ordered integral extraction would change the expression's domains"))
    variables = collect_free_indices!(Set{Symbolics.Num}(), expression, true)
    words = filter(word -> word.slot in variables, work.words)
    return (; expression, words, time, nodes=work.nodes)
end
