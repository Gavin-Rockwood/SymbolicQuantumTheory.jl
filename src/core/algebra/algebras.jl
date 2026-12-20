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

"""Instantiate a parameterized rule as a directed pair, if both stages succeed."""
function instantiate_rule(rule::ParametricRule, candidate)
    bindings = rule.match(candidate)
    bindings === nothing && return nothing
    bindings isa Tuple ||
        throw(ArgumentError("a parameterized rule matcher must return a tuple or nothing"))
    replacement = rule.build(bindings...)
    return replacement === nothing ? nothing : candidate => replacement
end

const AlgebraRule = Union{RewriteRule,ParametricRule}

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

    function Algebra(space::Union{Nothing,AbstractSpace}=nothing; products=(), actions=())
        check_defining_data(space)
        product_rules = algebra_rules(products)
        action_rules = algebra_rules(actions)
        for rule in product_rules
            validate_product_rule(rule, space)
        end
        for rule in action_rules
            validate_action_rule(rule, space)
        end
        return new(space, product_rules, action_rules)
    end
end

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

function build_algebra(space; products, actions, commutators)
    for entry in Iterators.flatten((products, actions, commutators))
        constructor = algebra_constructor(algebra_rule_lhs(entry))
        constructor === Algebra ||
            return constructor(space; products, actions, commutators)
    end
    isempty(commutators) || throw(ArgumentError("commutator rules require an algebra that supports them"))
    return Algebra(space; products, actions)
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

Bind an algebra from rules over existing maps and points.
"""
macro algebra(name, arguments...)
    name isa Symbol || throw(ArgumentError("@algebra expects a binding name"))
    length(arguments) in (1, 2) ||
        throw(ArgumentError("@algebra expects a rule block and optionally a space"))
    body = last(arguments)
    body isa Expr && body.head in (:block, :macrocall) ||
        throw(ArgumentError("@algebra expects rule sections"))

    sections = algebra_macro_entries!(Any[], body)
    if any(section -> section isa Expr && section.head === :macrocall &&
                       first(section.args) in (Symbol("@operator"), Symbol("@basis")), sections)
        return quantum_algebra_macro(name, arguments...)
    end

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

    keywords = Expr(:parameters, Expr(:kw, :products, Expr(:tuple, esc.(products)...)),
                    Expr(:kw, :actions, Expr(:tuple, esc.(actions)...)),
                    Expr(:kw, :commutators, Expr(:tuple, esc.(commutators)...)))
    supplied_space = length(arguments) == 2 ? esc(first(arguments)) : nothing
    call = Expr(:call, GlobalRef(@__MODULE__, :build_algebra), keywords, supplied_space)
    return Expr(:(=), esc(name), call)
end
