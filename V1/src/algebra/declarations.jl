struct GeneratorRule{F}
    left::Tuple{Symbol,Symbol}
    references::Tuple
    right::String
    location::LineNumberNode
    build::F
end

struct GeneratorRules{Kind,Entries}
    name::Symbol
    entries::Entries
end

GeneratorRules{Kind}(name, entries) where Kind = GeneratorRules{Kind,typeof(entries)}(name, entries)

"""A named, ordered declaration of exact products of two generators."""
const ProductRules = GeneratorRules{:product}
"""A named collection of oriented commutators of two generators."""
const CommutationRules = GeneratorRules{:commutation}
"""A named collection of oriented anticommutators of two generators."""
const AnticommutationRules = GeneratorRules{:anticommutation}

Base.length(rules::GeneratorRules) = length(rules.entries)
Base.iterate(rules::GeneratorRules, state=1) = iterate(rules.entries, state)
function Base.show(io::IO, rules::GeneratorRules{Kind}) where Kind
    print(io, Kind === :product ? "ProductRules" :
              Kind === :commutation ? "CommutationRules" : "AnticommutationRules")
    print(io, "(", repr(rules.name), ", ", length(rules), " rules)")
end

rule_error(location, message) =
    throw(ArgumentError("$(location.file):$(location.line): $message"))

function rule_generator_name(expr, operators)
    Meta.isexpr(expr, :., 2) && expr.args[1] === operators &&
        expr.args[2] isa QuoteNode && expr.args[2].value isa Symbol || return nothing
    return expr.args[2].value
end

function rule_pair(kind, lhs, operators, location)
    if kind === :product
        if Meta.isexpr(lhs, :call, 3)
            op, a, b = lhs.args
            if op === :^ && isequal(b, 2)
                b = a
            elseif op !== :*
                rule_error(location, "a product rule must start with two generators or a generator squared")
            end
        else
            rule_error(location, "a product rule must start with two generators or a generator squared")
        end
    else
        Meta.isexpr(lhs, :vect, 2) ||
            rule_error(location, "a bracket rule must start with [generator, generator]")
        a, b = lhs.args
    end
    left = (rule_generator_name(a, operators), rule_generator_name(b, operators))
    all(x -> x isa Symbol, left) || rule_error(location, "rule operands must refer to generators through $operators")
    return left
end

function collect_rule_references!(references, expr, operators)
    expr isa Expr && expr.head !== :quote || return references
    name = rule_generator_name(expr, operators)
    if name === nothing
        for component in expr.args
            collect_rule_references!(references, component, operators)
        end
    else
        push!(references, name)
    end
    return references
end

function rule_template_expr(kind::Symbol, name::Symbol, operators::Symbol, body;
                            source=LineNumberNode(0))
    Meta.isexpr(body, :block) || rule_error(source, "expected a begin ... end rule block")
    entries = Expr[]
    seen = Set{Tuple{Symbol,Symbol}}()
    location = source
    for statement in body.args
        if statement isa LineNumberNode
            location = statement
            continue
        end
        Meta.isexpr(statement, :call, 3) && first(statement.args) === :(=>) ||
            rule_error(location, "expected a rule of the form left => right")
        _, left, right = statement.args
        names = rule_pair(kind, left, operators, location)
        kind === :commutation && first(names) === last(names) && !isequal(right, 0) &&
            rule_error(location, "a generator commutes with itself")
        names in seen && rule_error(location, "duplicate rule for $names")
        kind !== :product && reverse(names) in seen &&
            rule_error(location, "a bracket rule already uses the reverse order $(reverse(names))")
        push!(seen, names)
        references = Tuple(unique(collect_rule_references!(Symbol[], right, operators)))
        build = Expr(:->, operators, Expr(:block, location, right))
        push!(entries, Expr(:call, GlobalRef(@__MODULE__, :GeneratorRule), QuoteNode(names),
            QuoteNode(references), string(right), QuoteNode(location), build))
    end
    constructor = Expr(:curly, GlobalRef(@__MODULE__, :GeneratorRules), QuoteNode(kind))
    return Expr(:call, constructor, QuoteNode(name), Expr(:tuple, entries...))
end

function rule_macro_expr(kind, name, binder, body, source)
    name isa Symbol || rule_error(source, "a rule template name must be a symbol")
    Meta.isexpr(binder, :(=), 2) && first(binder.args) === :operators && last(binder.args) isa Symbol ||
        rule_error(source, "expected operators=name before the rule block")
    return rule_template_expr(kind, name, last(binder.args), body; source)
end

"""
    @product_rules name operators=o begin
        o.a * o.b => replacement
        o.c^2 => replacement
    end

Bind a product-rule template that can be installed with `Algebra(; product_rules=name)`.
"""
macro product_rules(name, binder, body)
    return esc(Expr(:(=), name, rule_macro_expr(:product, name, binder, body, __source__)))
end
macro product_rules(binder, body)
    return esc(rule_macro_expr(:product, :product, binder, body, __source__))
end

"""
    @commutation_rules name operators=o begin
        [o.a, o.b] => commutator
    end

Bind a commutation-rule template. Each declaration rewrites `o.a*o.b` to
`o.b*o.a + commutator`.
"""
macro commutation_rules(name, binder, body)
    return esc(Expr(:(=), name, rule_macro_expr(:commutation, name, binder, body, __source__)))
end
macro commutation_rules(binder, body)
    return esc(rule_macro_expr(:commutation, :commutation, binder, body, __source__))
end

"""
    @anticommutation_rules name operators=o begin
        [o.a, o.b] => anticommutator
    end

Bind an anticommutation-rule template. Each declaration rewrites `o.a*o.b`
to `anticommutator - o.b*o.a`. For repeated operands it rewrites the square
to half the anticommutator.
"""
macro anticommutation_rules(name, binder, body)
    return esc(Expr(:(=), name, rule_macro_expr(:anticommutation, name, binder, body, __source__)))
end
macro anticommutation_rules(binder, body)
    return esc(rule_macro_expr(:anticommutation, :anticommutation, binder, body, __source__))
end

function normalize_generator_rules(::Type{T}, templates) where T
    result = templates isa Tuple ? templates : (templates,)
    all(x -> x isa T, result) || throw(ArgumentError("expected $T or a tuple of those templates"))
    return result
end

function index_generator_rules(templates, names, derived; bracket=false, inherited=())
    rows = Dict{Symbol,Dict{Symbol,Any}}()
    for template in templates, rule in template
        a, b = rule.left
        for operand in (a,b)
            operand in names || rule_error(rule.location, "undeclared generator $operand")
        end
        for operator in rule.references
            operator in names || haskey(derived, operator) ||
                rule_error(rule.location, "rule replacement refers to undeclared operator $operator")
        end
        rule_kind(template) === :commutation && a === b && continue
        row = get!(() -> Dict{Symbol,Any}(), rows, a)
        haskey(row, b) && rule_error(rule.location, "duplicate rule for ($a, $b)")
        if bracket && a !== b
            reverse_found = haskey(get(rows, b, (;)), a) ||
                any(p -> haskey(get(p.brackets, b, (;)), a), inherited)
            reverse_found && rule_error(rule.location, "a bracket rule already uses the reverse order ($b, $a)")
        end
        row[b] = (kind=rule_kind(template), rule=rule)
    end
    return (; (a => (; values...) for (a, values) in rows)...)
end

rule_kind(::GeneratorRules{Kind}) where Kind = Kind
