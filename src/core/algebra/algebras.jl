"""
    ParametricRule(match, build)

Match an expression to a tuple of bindings and construct a replacement by
passing those bindings to `build`. Return `nothing` from either callable to
leave the expression open.
"""
struct ParametricRule{M,B}
    match::M
    build::B
end

struct ScopedParametricMatcher{F}
    match::F
end

parametric_bindings(matcher, candidate, relations) = matcher(candidate)
parametric_bindings(matcher::ScopedParametricMatcher, candidate, relations) = matcher.match(candidate, relations)

"""Instantiate a parameterized rule as a directed pair, if both stages succeed."""
function instantiate_rule(rule::ParametricRule, candidate, relations::Relations=Relations())
    bindings = parametric_bindings(rule.match, candidate, relations)
    bindings === nothing && return nothing
    bindings isa Tuple ||
        throw(ArgumentError("a parameterized rule matcher must return a tuple or nothing"))
    replacement = rule.build(bindings...)
    return replacement === nothing ? nothing : candidate => replacement
end

const AlgebraRule = Union{RewriteRule,ParametricRule}

struct RuleAlgebraFactory{D<:NamedTuple,F}
    defaults::D
    build::F
end

function (factory::RuleAlgebraFactory)(; kwargs...)
    for name in keys(kwargs)
        haskey(factory.defaults, name) &&
            !(getproperty(factory.defaults, name) isa Union{Function,Type,Module}) ||
            throw(ArgumentError("unknown algebra input $name"))
    end
    defaults = merge(factory.defaults, (; kwargs...))
    bound = RuleAlgebraFactory(defaults, factory.build)
    return factory.build(defaults, bound)
end

"""
    Algebra([space]; products=(), actions=())

Collect ordered map rules and application rules. Entries can be directed
`RewriteRule`s, pairs `lhs => rhs`, or `ParametricRule`s. With a space supplied, the rules act
on that space alone. Otherwise each rule can have its own compatible endpoints.
"""
struct Algebra
    space::Union{Nothing,AbstractSpace}
    products::Tuple{Vararg{AlgebraRule}}
    actions::Tuple{Vararg{AlgebraRule}}
    _factory::Union{Nothing,RuleAlgebraFactory}

    function Algebra(space::Union{Nothing,AbstractSpace}=nothing; products=(), actions=(),
                     factory::Union{Nothing,RuleAlgebraFactory}=nothing)
        check_defining_data(space)
        product_rules = algebra_rules(products)
        action_rules = algebra_rules(actions)
        for rule in product_rules
            validate_product_rule(rule, space)
        end
        for rule in action_rules
            validate_action_rule(rule, space)
        end
        return new(space, product_rules, action_rules, factory)
    end
end

function (value::Algebra)(; kwargs...)
    factory = getfield(value, :_factory)
    if factory === nothing
        isempty(kwargs) || throw(ArgumentError("this algebra has no named declaration inputs"))
        return value
    end
    result = factory(; kwargs...)
    result isa Algebra || throw(ArgumentError("rebinding cannot change the algebra's type"))
    return result
end

Base.propertynames(::Algebra, private::Bool=false) =
    private ? (:space, :products, :actions, :_factory) : (:space, :products, :actions)

algebra_rule(rule::AlgebraRule) = rule
algebra_rule(pair::Pair) = RewriteRule(first(pair), last(pair))
algebra_rule(entry) = throw(ArgumentError("an algebra rule must be a Pair, RewriteRule or ParametricRule"))

algebra_rules(entries::Tuple) = map(algebra_rule, entries)
algebra_rules(entry::Union{Pair,AlgebraRule}) = (algebra_rule(entry),)
algebra_rules(entries) = throw(ArgumentError("supply an ordered tuple of algebra rules"))

validate_product_rule(::ParametricRule, space) = nothing
validate_action_rule(::ParametricRule, space) = nothing

function validate_product_rule(rule::RewriteRule, space)
    left, right = rule.from, rule.to
    left isa Map && right isa Map ||
        throw(ArgumentError("product rules must relate parallel maps"))
    if space !== nothing &&
       !(isequal(domain(left), space) && isequal(codomain(left), space))
        throw(DimensionMismatch("product rules must be endomaps of the algebra's space"))
    end
    return nothing
end

is_algebra_application(value) = value isa Union{Point,Map} && value.method === evaluate &&
    length(value.arguments) == 2 && first(value.arguments) isa Map

function validate_action_rule(rule::RewriteRule, space)
    left, right = rule.from, rule.to
    is_algebra_application(left) ||
        throw(ArgumentError("an action rule must start with a symbolic map application"))
    applied = first(left.arguments)
    if space !== nothing &&
       !(isequal(domain(applied), space) && isequal(codomain(applied), space))
        throw(DimensionMismatch("action rules must apply an endomap of the algebra's space"))
    end
    target = codomain(applied)
    belongs(left, target) && belongs(right, target) ||
        throw(DimensionMismatch("both sides of an action rule must belong to the map's codomain"))
    domain_conditions(left)
    domain_conditions(right)
    return nothing
end

algebra_identity(value::Algebra) = (value.space, value.products, value.actions)
Base.isequal(left::Algebra, right::Algebra) = isequal(algebra_identity(left), algebra_identity(right))
Base.:(==)(left::Algebra, right::Algebra) = isequal(left, right)
Base.hash(value::Algebra, seed::UInt) = hash(algebra_identity(value), hash(Algebra, seed))

algebra_constructor(value) = Algebra
algebra_rule_lhs(entry::Pair) = first(entry)
algebra_rule_lhs(entry::RewriteRule) = entry.from
algebra_rule_lhs(entry) = nothing

function build_algebra(space; products, actions, commutators, factory=nothing)
    for entry in Iterators.flatten((products, actions, commutators))
        constructor = algebra_constructor(algebra_rule_lhs(entry))
        constructor === Algebra ||
            return constructor(space; products, actions, commutators, factory)
    end
    isempty(commutators) || throw(ArgumentError("commutator rules require an algebra that supports them"))
    return Algebra(space; products, actions, factory)
end

function algebra_local_names!(names, binding)
    if binding isa Symbol
        push!(names, binding)
    elseif binding isa Expr
        if binding.head in (:(::), :(...), :kw, :(=))
            algebra_local_names!(names, first(binding.args))
        elseif binding.head in (:tuple, :parameters)
            for item in binding.args
                algebra_local_names!(names, item)
            end
        end
    end
    return names
end

function algebra_input_names!(names, expression, locals=Set{Symbol}())
    if expression isa Symbol
        Base.isidentifier(String(expression)) && !(expression in locals) && push!(names, expression)
    elseif expression isa Expr && expression.head !== :quote
        if expression.head === :->
            parameters, body = expression.args
            algebra_input_names!(names, body, algebra_local_names!(copy(locals), parameters))
        elseif expression.head === :let
            bindings, body = expression.args
            scope = copy(locals)
            for binding in algebra_macro_entries!(Any[], bindings)
                if binding isa Expr && binding.head === :(=)
                    lhs, rhs = binding.args
                    algebra_input_names!(names, rhs, scope)
                    algebra_local_names!(scope, lhs)
                else
                    algebra_local_names!(scope, binding)
                end
            end
            algebra_input_names!(names, body, scope)
        elseif expression.head in (:generator, :for)
            body, iterators = expression.head === :generator ?
                (first(expression.args), expression.args[2:end]) :
                (last(expression.args), [first(expression.args)])
            scope = copy(locals)
            for iterator in iterators
                if iterator isa Expr && iterator.head === :(=)
                    lhs, rhs = iterator.args
                    algebra_input_names!(names, rhs, scope)
                    algebra_local_names!(scope, lhs)
                else
                    algebra_input_names!(names, iterator, scope)
                end
            end
            algebra_input_names!(names, body, scope)
        elseif expression.head in (:kw, :(=))
            algebra_input_names!(names, last(expression.args), locals)
        elseif expression.head === :block
            scope = copy(locals)
            for item in expression.args
                algebra_input_names!(names, item, scope)
                if item isa Expr && item.head === :(=)
                    algebra_local_names!(scope, first(item.args))
                end
            end
        else
            for item in expression.args
                algebra_input_names!(names, item, locals)
            end
        end
    end
    return names
end

function algebra_macro_entries!(destination, value)
    if value isa Expr && value.head === :block
        for entry in value.args
            algebra_macro_entries!(destination, entry)
        end
    elseif !(value isa LineNumberNode)
        push!(destination, value)
    end
    return destination
end

"""
    @algebra name [space] begin
        @products begin
            composite => simplified_map
        end
        @actions begin
            map(point) => result
        end
    end

Bind the algebra to `name`. For a rule-only block, the first evaluated
left-hand side that supplies a specialized constructor determines the algebra
type. Ordinary map and point rules fall back to `Algebra`.

A rule-only declaration captures its inputs. Call the returned algebra with
keyword overrides such as `bundle(; B=B₂, π=π₂, s=s₂)` to reconstruct the
rules with new inputs. Omitted inputs retain the captured values.

When a declaration extension is available, select its formalism with
`@algebra name{Formalism} [space] begin ... end` or with
`@formalism Formalism` inside the declaration block. Use a module-scope
binding or a qualified name for the formalism. The selected formalism
determines the available declaration sections.
"""
macro algebra(name, arguments...)
    return algebra_declaration(__module__, name, arguments...)
end

algebra_declaration(caller, name, arguments...) = rule_algebra_macro(name, arguments...)

function algebra_macro_sections(arguments)
    length(arguments) in (1, 2) ||
        throw(ArgumentError("@algebra expects a rule block and optionally a space"))
    body = last(arguments)
    body isa Expr && body.head in (:block, :macrocall) ||
        throw(ArgumentError("@algebra expects rule sections"))
    return algebra_macro_entries!(Any[], body)
end

function rule_algebra_macro(name, arguments...; constructor=GlobalRef(@__MODULE__, :build_algebra))
    name isa Symbol || throw(ArgumentError("@algebra expects a binding name"))
    sections = algebra_macro_sections(arguments)
    products, actions, commutators = Any[], Any[], Any[]
    for section in sections
        section isa Expr && section.head === :macrocall && length(section.args) == 3 ||
            throw(ArgumentError("@algebra expects @products, @actions or @commutators sections"))
        section_name, _, entries = section.args
        destination = if section_name === Symbol("@products")
            products
        elseif section_name === Symbol("@actions")
            actions
        elseif section_name === Symbol("@commutators")
            commutators
        else
            throw(ArgumentError("unknown @algebra section $section_name"))
        end
        algebra_macro_entries!(destination, entries)
    end

    supplied_space = length(arguments) == 2 ? first(arguments) : nothing
    inputs = Symbol[]
    for item in (supplied_space, products..., actions..., commutators...)
        algebra_input_names!(inputs, item)
    end
    unique!(inputs)

    bindings, factory = gensym(:bindings), gensym(:factory)
    keywords = Expr(:parameters, Expr(:kw, :products, Expr(:tuple, products...)),
                    Expr(:kw, :actions, Expr(:tuple, actions...)),
                    Expr(:kw, :commutators, Expr(:tuple, commutators...)),
                    Expr(:kw, :factory, factory))
    call = Expr(:call, constructor, keywords, supplied_space)
    locals = [Expr(:(=), input, Expr(:., bindings, QuoteNode(input))) for input in inputs]
    builder = Expr(:->, Expr(:tuple, bindings, factory), Expr(:let, Expr(:block, locals...), call))
    defaults_type = Expr(:curly, GlobalRef(Core, :NamedTuple), QuoteNode(Tuple(inputs)))
    defaults = Expr(:call, defaults_type, Expr(:tuple, inputs...))
    reusable = Expr(:call, GlobalRef(@__MODULE__, :RuleAlgebraFactory), defaults, builder)
    return esc(Expr(:(=), name, Expr(:call, reusable)))
end
