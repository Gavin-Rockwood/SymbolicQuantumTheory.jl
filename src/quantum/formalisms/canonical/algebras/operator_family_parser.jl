function read_operator_family_specification(section)
    section isa Expr && section.head === :macrocall && first(section.args) === Symbol("@operator") ||
        return nothing
    entries = section.args[3:end]
    isempty(entries) && return nothing
    declaration = first(entries)
    family = declaration isa Expr && declaration.head === :call
    has_flags = any(entry -> entry isa QuoteNode, entries)
    family || has_flags || return nothing
    name = family ? first(declaration.args) : declaration
    bindings = family ? Tuple(declaration.args[2:end]) : ()
    slots = map(bindings) do binding
        binding isa Symbol && return (binding, nothing)
        binding isa Expr && binding.head === :call && length(binding.args) == 3 &&
            first(binding.args) in (:∈, :in) && binding.args[2] isa Symbol ||
            throw(ArgumentError("each operator family argument needs a name or a name ∈ domain"))
        parameter, domain = binding.args[2:3]
        return parameter, Some(family_range_expression(domain, ()))
    end
    parameters = map(first, slots)
    domains = map(last, slots)
    name isa Symbol && (!family || !isempty(parameters)) && allunique(parameters) ||
        throw(ArgumentError("write @operator D(α, ...) with distinct scalar argument names"))
    flags = map(entries[2:end]) do flag
        flag isa QuoteNode && flag.value in (:hermitian, :unitary) ||
            throw(ArgumentError("operator property flags must be :hermitian or :unitary"))
        return flag.value
    end
    allunique(flags) || throw(ArgumentError("operator property flags must be distinct"))
    any(domain -> domain !== nothing && family_mentions_label(something(domain), parameters), domains) &&
        throw(ArgumentError("operator index domains must be independent of family arguments"))
    return (; name, parameters, domains, flags)
end

function operator_family_application(expression)
    reversed = expression isa Expr && expression.head === Symbol("'") && length(expression.args) == 1
    application = reversed ? only(expression.args) : expression
    if application isa Expr && application.head === :call && length(application.args) == 2 &&
       first(application.args) === :adjoint
        reversed = !reversed
        application = last(application.args)
    end
    application isa Expr && application.head === :call && first(application.args) isa Symbol ||
        return nothing
    return (; name=first(application.args), indices=Tuple(application.args[2:end]), adjointed=reversed)
end

function operator_family_pattern(expression, families)
    pattern = operator_family_application(expression)
    pattern === nothing && return nothing
    family = findfirst(declaration -> declaration.name === pattern.name, families)
    family === nothing && return nothing
    length(pattern.indices) == length(families[family].parameters) ||
        throw(ArgumentError("wrong number of arguments for operator family $(pattern.name)"))
    all(index -> index isa Union{Symbol,Number}, pattern.indices) ||
        throw(ArgumentError("operator family patterns require argument names or literal scalars"))
    return pattern
end

function operator_family_pattern_key(patterns)
    slots = Dict{Symbol,Int}()
    return map(patterns) do pattern
        indices = map(pattern.indices) do index
            index isa Symbol || return (:literal, index)
            slot = get!(slots, index) do
                length(slots) + 1
            end
            return (:argument, slot)
        end
        (pattern.name, indices, pattern.adjointed)
    end
end

function check_unique_operator_pattern!(seen, patterns, description)
    key = operator_family_pattern_key(Tuple(patterns))
    key in seen && throw(ArgumentError("duplicate $description operator family pattern"))
    push!(seen, key)
    return nothing
end

function operator_family_pattern_expr(pattern)
    constructor = GlobalRef(@__MODULE__, :OperatorFamilyPattern)
    return :($constructor($(QuoteNode(pattern.name)), $(QuoteNode(pattern.indices)), $(pattern.adjointed)))
end

function operator_family_callback(patterns, rhs, labels, local_names, captures)
    arguments = unique(Symbol[index for pattern in patterns for index in pattern.indices if index isa Symbol])
    any(in(labels), arguments) &&
        throw(ArgumentError("operator pattern arguments must differ from basis labels"))
    any(in(local_names), arguments) &&
        throw(ArgumentError("operator pattern arguments cannot shadow declared algebra names"))
    bindings = gensym(:operator_bindings)
    assignments = [:(local $arg = $(GlobalRef(Core, :getfield))($bindings, $(QuoteNode(arg)))) for arg in arguments]
    algebra_input_names!(captures, rhs, union(local_names, arguments, labels))
    return Expr(:->, Expr(:tuple, bindings, labels...), Expr(:block, assignments..., rhs))
end

function parameterized_product_rule(rule, families, local_names, captures, seen)
    rule isa Expr && rule.head === :call && length(rule.args) == 3 && first(rule.args) === :(=>) ||
        return rule
    lhs, rhs = rule.args[2:3]
    lhs isa Expr && lhs.head === :call && first(lhs.args) === :* || return rule
    patterns = map(factor -> operator_family_pattern(factor, families), lhs.args[2:end])
    all(isnothing, patterns) && return rule
    all(!isnothing, patterns) ||
        throw(ArgumentError("parameterized products must consist of operator family patterns"))
    check_unique_operator_pattern!(seen, patterns, "product")
    build = operator_family_callback(patterns, family_action_expression(rhs, ()), (), local_names, captures)
    constructor = GlobalRef(@__MODULE__, :ParametricQuantumProduct)
    return :($constructor($(Expr(:tuple, map(operator_family_pattern_expr, patterns)...)), $build))
end

function parameterized_adjoint_rule(rule, families, local_names, captures, seen)
    lhs, rhs = rule.args[2:3]
    pattern = operator_family_pattern(lhs, families)
    pattern === nothing && throw(ArgumentError("@adjoints needs a declared operator family pattern"))
    pattern.adjointed && throw(ArgumentError("write an unadjoined operator family on the left of @adjoints"))
    pattern.name in seen && throw(ArgumentError("operator family $(pattern.name) already has a declared adjoint"))
    push!(seen, pattern.name)
    build = operator_family_callback((pattern,), rhs, (), local_names, captures)
    constructor = GlobalRef(@__MODULE__, :ParametricQuantumAdjoint)
    return :($constructor($(operator_family_pattern_expr(pattern)), $build))
end

function parameterized_basis_rule(lhs, rhs, families, basis, local_names, captures, seen)
    pattern = operator_family_pattern(lhs, families)
    pattern === nothing && throw(ArgumentError("basis action needs a declared operator family pattern"))
    check_unique_operator_pattern!(seen, (pattern,), "basis action")
    build = operator_family_callback((pattern,), rhs, basis.labels, local_names, captures)
    constructor = GlobalRef(@__MODULE__, :ParametricBasisAction)
    return :($constructor($(operator_family_pattern_expr(pattern)), $build))
end

function declared_family_identity(rule, space, local_names, captures)
    rule isa Expr && rule.head === :call && length(rule.args) == 3 && first(rule.args) === :(==) ||
        throw(ArgumentError("write @identity left == right"))
    lhs, rhs = rule.args[2:3]
    if rhs === :I
        rhs = :($(GlobalRef(@__MODULE__, :operator))($(GlobalRef(@__MODULE__, :identitymap))($space)))
    else
        algebra_input_names!(captures, rhs, local_names)
    end
    algebra_input_names!(captures, lhs, local_names)
    return :($(GlobalRef(@__MODULE__, :Equation))($lhs, $rhs))
end
