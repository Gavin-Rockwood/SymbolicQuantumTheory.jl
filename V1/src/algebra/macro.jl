const ALGEBRA_SETTINGS = (
    :generators, :adjoints, :rules, :invertible_generators, :family_factory,
    :representation, :product_rule, :parameters, :generator_notation,
    :ladder_basis, :spin_basis, :basis_targets, :families, :derived,
    :product_rules, :commutation_rules, :anticommutation_rules,
)

algebra_syntax_error(source, message) =
    throw(ArgumentError("@algebra at $(source.file):$(source.line): $message"))

"""Declare a named symbolic algebra and its optional generators, rules, families, and representations.

    @algebra name operators=o begin
        @generators n a adag
        @adjoints begin
            n => n
            a => adag
        end
        @commutation_rules begin
            [o.a, o.adag] => 1
        end
        ladder_basis = (:a, :adag, :n)
    end

Use `parent=base` before `operators=o` to extend an existing declaration.
The operator namespace is local to rule, eigenfamily, derived operator, and
representation expressions. The macro binds only the resulting [`Algebra`](@ref).
"""
macro algebra(name, args...)
    source = __source__
    eigenfamily_name(name) || algebra_syntax_error(source, "expected a name for the algebra")
    length(args) in (2, 3) ||
        algebra_syntax_error(source, "expected name [parent=base] operators=o begin ... end")
    namespace_arg, body = args[end-1:end]
    Meta.isexpr(namespace_arg, :(=), 2) && first(namespace_arg.args) === :operators &&
        eigenfamily_name(last(namespace_arg.args)) ||
        algebra_syntax_error(source, "expected an operator namespace binding such as operators=o")
    namespace = last(namespace_arg.args)
    if length(args) == 3
        parent = first(args)
        Meta.isexpr(parent, :(=), 2) && first(parent.args) === :parent ||
            algebra_syntax_error(source, "expected parent=base before operators=$namespace")
    end
    Meta.isexpr(body, :block) || algebra_syntax_error(source, "expected a begin ... end block")

    keywords = Dict{Symbol,Any}(:name => QuoteNode(name))
    seen_sections = Set{Symbol}()
    parameters, families, representations = Pair{Symbol,Any}[], Pair{Symbol,Any}[], Pair{Symbol,Any}[]
    notation = nothing
    checked_generators = Tuple{Symbol,LineNumberNode,String}[]
    for statement in body.args
        if statement isa LineNumberNode
            source = statement
        elseif Meta.isexpr(statement, :(=), 2)
            key, value = statement.args
            key in ALGEBRA_SETTINGS ||
                algebra_syntax_error(source, "unknown algebra setting $(repr(key))")
            algebra_keyword!(keywords, key, value, source)
        elseif Meta.isexpr(statement, :macrocall)
            section, line, parts... = statement.args
            section isa Symbol || algebra_syntax_error(source, "expected an algebra section")
            if section ∉ (Symbol("@eigenfamily"), Symbol("@representation"))
                section in seen_sections &&
                    algebra_syntax_error(line, "duplicate $section section")
                push!(seen_sections, section)
            end
            if section === Symbol("@generators") || section === Symbol("@invertible")
                key = section === Symbol("@generators") ? :generators : :invertible_generators
                names = algebra_generator_list(parts, line, section)
                algebra_keyword!(keywords, key, Expr(:tuple, QuoteNode.(names)...), line)
            elseif section === Symbol("@adjoints")
                block = algebra_section(parts, line, section)
                adjoints = algebra_adjoints(block, line)
                algebra_keyword!(keywords, :adjoints, algebra_named_tuple(adjoints), line)
            elseif section in (Symbol("@product_rules"), Symbol("@commutation_rules"), Symbol("@anticommutation_rules"))
                key = Symbol(String(section)[2:end])
                kind = Symbol(first(split(String(key), '_')))
                block = algebra_section(parts, line, section)
                value = rule_template_expr(kind, name, namespace, block; source=line)
                algebra_keyword!(keywords, key, value, line)
            elseif section === Symbol("@parameters")
                block = algebra_section(parts, line, section)
                parameters = algebra_assignments(block, line, section)
                namespace in first.(parameters) &&
                    algebra_syntax_error(line, "parameter `$namespace` conflicts with the operator namespace")
                parameter_values = (key => key for (key, _) in parameters)
                algebra_keyword!(keywords, :parameters, algebra_named_tuple(parameter_values), line)
            elseif section === Symbol("@derived")
                block = algebra_section(parts, line, section)
                declarations = algebra_assignments(block, line, section)
                builders = (key => Expr(:->, namespace, rhs) for (key, rhs) in declarations)
                algebra_keyword!(keywords, :derived, algebra_named_tuple(builders), line)
            elseif section === Symbol("@eigenfamily")
                length(parts) == 2 ||
                    algebra_syntax_error(line, "expected @eigenfamily name(labels...) begin ... end")
                family_name, template = eigenfamily_declaration(parts[1], namespace_arg, parts[2])
                algebra_entry!(families, family_name, template, line, "family")
            elseif section === Symbol("@representation")
                target, builders = algebra_representation(parts, namespace, line, checked_generators)
                algebra_entry!(representations, target, algebra_named_tuple(builders), line, "representation target")
            elseif section === Symbol("@notation")
                block = algebra_section(parts, line, section)
                notation = algebra_named_tuple(algebra_notation(block, line, checked_generators))
            else
                algebra_syntax_error(line, "unknown algebra section $section")
            end
        else
            algebra_syntax_error(source, "expected an algebra section or a keyword setting")
        end
    end

    if !isempty(families)
        external = get(keywords, :families, algebra_named_tuple(()))
        keywords[:families] = Expr(:call, GlobalRef(@__MODULE__, :algebra_merge_families),
            external, algebra_named_tuple(families), QuoteNode(__source__))
    end
    if !isempty(representations)
        fallback = get(keywords, :representation, nothing)
        keywords[:representation] = Expr(:call, GlobalRef(@__MODULE__, :algebra_representation_callback),
            algebra_named_tuple(representations), fallback)
        targets = Expr(:tuple, QuoteNode.(first.(representations))...)
        keywords[:basis_targets] = Expr(:call, GlobalRef(@__MODULE__, :algebra_representation_targets),
            get(keywords, :basis_targets, nothing), targets)
    end
    if notation !== nothing
        fallback = get(keywords, :generator_notation, GlobalRef(@__MODULE__, :no_generator_notation))
        keywords[:generator_notation] = Expr(:call, GlobalRef(@__MODULE__, :algebra_notation_callback),
            notation, fallback)
    end
    constructor = Expr(:call, GlobalRef(@__MODULE__, :Algebra),
        Expr(:parameters, (Expr(:kw, key, value) for (key, value) in keywords)...))
    bindings = Expr(:block, (Expr(:(=), key, value) for (key, value) in parameters)...)
    if length(args) == 3
        inherited = gensym(:parent)
        push!(constructor.args, inherited)
        parent_value = Expr(:call, GlobalRef(@__MODULE__, :algebra_parent),
            last(parent.args), QuoteNode(__source__))
        pushfirst!(bindings.args, Expr(:(=), inherited, parent_value))
    end
    if !isempty(checked_generators)
        constructor = Expr(:call, GlobalRef(@__MODULE__, :algebra_validate_generators),
            constructor, QuoteNode(Tuple(checked_generators)))
    end
    esc(Expr(:(=), name, Expr(:let, bindings, Expr(:block, constructor))))
end

function algebra_keyword!(keywords, key, value, source)
    haskey(keywords, key) && algebra_syntax_error(source, "duplicate setting `$key`")
    keywords[key] = value
end

algebra_named_tuple(entries) = Expr(:tuple, Expr(:parameters,
    (Expr(:kw, key, value) for (key, value) in entries)...))

function algebra_entry!(entries, key, value, source, description)
    key in first.(entries) && algebra_syntax_error(source, "duplicate $description `$key`")
    push!(entries, key => value)
end

function algebra_section(args, source, section)
    length(args) == 1 && Meta.isexpr(only(args), :block) ||
        algebra_syntax_error(source, "expected $section begin ... end")
    only(args)
end

function algebra_generator_list(args, source, section)
    declarations = if length(args) == 1 && Meta.isexpr(only(args), :block)
        filter(x -> !(x isa LineNumberNode), only(args).args)
    elseif length(args) == 1 && Meta.isexpr(only(args), :tuple)
        only(args).args
    else
        args
    end
    all(eigenfamily_name, declarations) && !isempty(declarations) ||
        algebra_syntax_error(source, "expected $section followed by generator names")
    allunique(declarations) || algebra_syntax_error(source, "duplicate name in $section")
    declarations
end

function algebra_block_entries(block, source, assignment, section)
    entries = Tuple{LineNumberNode,Any,Any}[]
    for statement in block.args
        if statement isa LineNumberNode
            source = statement
            continue
        end
        if assignment
            Meta.isexpr(statement, :(=), 2) ||
                algebra_syntax_error(source, "expected name = expression in $section")
            left, right = statement.args
        else
            Meta.isexpr(statement, :call, 3) && first(statement.args) === :(=>) ||
                algebra_syntax_error(source, "expected left => right in $section")
            _, left, right = statement.args
        end
        push!(entries, (source, left, right))
    end
    entries
end

function algebra_assignments(block, source, section)
    entries = Pair{Symbol,Any}[]
    for (line, name, rhs) in algebra_block_entries(block, source, true, section)
        eigenfamily_name(name) || algebra_syntax_error(line, "expected a name in $section")
        algebra_entry!(entries, name, Expr(:block, line, rhs), line, "name in $section")
    end
    entries
end

function algebra_adjoints(block, source)
    entries = Pair{Symbol,Any}[]
    for (line, left, right) in algebra_block_entries(block, source, false, "@adjoints")
        eigenfamily_name(left) && eigenfamily_name(right) ||
            algebra_syntax_error(line, "expected generator names in @adjoints")
        for (name, partner) in ((left, right), (right, left))
            previous = findfirst(entry -> first(entry) === name, entries)
            if previous === nothing
                push!(entries, name => QuoteNode(partner))
            elseif last(entries[previous]).value !== partner
                algebra_syntax_error(line, "conflicting adjoint partners for `$name`")
            end
        end
    end
    entries
end

function algebra_representation(parts, namespace, source, declarations)
    length(parts) == 2 && eigenfamily_name(first(parts)) && Meta.isexpr(last(parts), :block) ||
        algebra_syntax_error(source, "expected @representation target begin ... end")
    target, block = parts
    entries = Pair{Symbol,Any}[]
    for (line, left, right) in algebra_block_entries(block, source, false, "@representation")
        Meta.isexpr(left, :., 2) && first(left.args) === namespace &&
            last(left.args) isa QuoteNode && eigenfamily_name(last(left.args).value) ||
            algebra_syntax_error(line, "expected $namespace.generator => expression in @representation")
        name = last(left.args).value
        algebra_entry!(entries, name, Expr(:->, namespace, Expr(:block, line, right)),
            line, "generator in representation `$target`")
        push!(declarations, (name, line, "@representation `$target`"))
    end
    target, entries
end

function algebra_notation(block, source, declarations)
    entries = Pair{Symbol,Any}[]
    for (line, name, rhs) in algebra_block_entries(block, source, false, "@notation")
        eigenfamily_name(name) || algebra_syntax_error(line, "expected a generator name in @notation")
        algebra_entry!(entries, name, Expr(:->, :latex, Expr(:block, line, rhs)), line, "generator in @notation")
        push!(declarations, (name, line, "@notation"))
    end
    entries
end

function algebra_parent(parent, source)
    parent isa Algebra || algebra_syntax_error(source, "parent must be an Algebra")
    parent
end

function algebra_merge_families(external, inline, source)
    external isa NamedTuple || algebra_syntax_error(source, "families must be a named tuple")
    for name in keys(inline)
        haskey(external, name) && algebra_syntax_error(source, "duplicate family `$name`")
    end
    merge(external, inline)
end

function algebra_validate_generators(algebra, declarations)
    for (name, source, section) in declarations
        name in algebra.generators ||
            algebra_syntax_error(source, "unknown generator `$name` in $section")
    end
    algebra
end

function algebra_representation_callback(representations, fallback)
    function convert_generator(node, target)
        builders = get(representations, target, (;))
        builder = get(builders, node.atom.name, nothing)
        if builder !== nothing && node.atom.data.label === nothing
            return builder(operators(node.atom.data.space))
        end
        fallback === nothing ? nothing : fallback(node, target)
    end
end

function algebra_representation_targets(targets, declared)
    targets === nothing || (targets isa Tuple{Vararg{Symbol}} && allunique(targets)) ||
        throw(ArgumentError("basis_targets must be a tuple of distinct symbols"))
    Tuple(union(something(targets, (:ladder, :quadrature)), declared))
end

function algebra_notation_callback(entries, fallback)
    function format_generator(name, latex)
        builder = get(entries, name, nothing)
        builder === nothing || return builder(latex)
        fallback === nothing ? nothing : fallback(name, latex)
    end
end
