include("declarations.jl")

"""
    Algebra(; generators=(), adjoints=(;), rules=QAlgebraRules(),
            invertible_generators=(), family_factory=no_eigenfamily,
            representation=no_representation, product_rule=nothing, parameters=(;),
            generator_notation=no_generator_notation, ladder_basis=nothing, spin_basis=nothing,
            basis_targets=nothing, families=(;), name=nothing, derived=(;),
            product_rules=(), commutation_rules=(), anticommutation_rules=())

Declare a symbolic algebra. Each entry of `families` builds a callable
EigenFamily from a space and is discoverable through `eigenfamilies(h)`. Generator names and adjoint pairs are explicit;
undeclared adjoints remain formal. Rules use the same validated rewriting path
for custom and built-in algebras. Optional callbacks provide state families and
representation conversions. `basis_targets` declares the symbols accepted by
`representation(generator,target)`; an omitted declaration retains legacy
handling of `:ladder` and `:quadrature`. `product_rule(a, b)` returns a replacement or
`nothing`; it is installed as a native simplify rule and only receives declared
generators on the same space whose algebra owns that callback. Adjoint mappings
must be involutive. `generator_notation(name, latex)` can return a named tuple
`(label=..., scripted=...)` or `nothing` to keep default notation. The optional
solver bases declare generators ordered as `(lower, raise, number)` for bosonic
CCR or `(x, y, z)` for Pauli relations. They assert those relations; the solver
does not discover them. Callbacks and parameter values must be pure/immutable.
Named product and bracket templates compile to oriented generator rewrites.
Within a layer, exact products take precedence over bracket rules and the
legacy callback. A derived operator is a builder receiving the operator
namespace for a space.
"""
struct Algebra{F,R,G,P,N}
    generators::Tuple
    adjoints::NamedTuple
    rules::QAlgebraRules
    invertible_generators::Tuple
    family_factory::F
    representation::R
    product_rule::G
    parameters::P
    generator_notation::N
    ladder_basis::Union{Nothing,NTuple{3,Symbol}}
    spin_basis::Union{Nothing,NTuple{3,Symbol}}
    basis_targets::Union{Nothing,Tuple{Vararg{Symbol}}}
    families::NamedTuple
    declared_rules::QAlgebraRules
    products::Tuple
    name::Union{Nothing,Symbol}
    derived::NamedTuple
    product_templates::Tuple
    commutation_templates::Tuple
    anticommutation_templates::Tuple
end

generator_rule_layer(callback, names; exact=(;), brackets=(;)) = (; callback, names, exact, brackets)

function Algebra(names, pairs, rules, invertibles, factory, representation, product,
                 parameters, notation, ladder, spin, targets, families, declared, products)
    layers = map(p -> haskey(p, :exact) ? p : generator_rule_layer(p.callback, p.names), products)
    Algebra(names, pairs, rules, invertibles, factory, representation, product,
            parameters, notation, ladder, spin, targets, families, declared, layers,
            nothing, (;), (), (), ())
end

# Compatibility for positional construction with already assembled rules.
function Algebra(names, pairs, rules, invertibles, factory, representation, product,
                 parameters, notation, ladder, spin, targets)
    products = product === nothing ? () : ((callback=product, names=names),)
    Algebra(names, pairs, rules, invertibles, factory, representation, product,
            parameters, notation, ladder, spin, targets, (;), rules, products)
end

no_eigenfamily(h, name) = throw(ArgumentError("no default family $name on this algebra"))
no_representation(x, target) = nothing
no_generator_notation(name, latex) = nothing

Algebra(generators,adjoints,rules,invertible,factory,representation,product,parameters) =
    Algebra(generators,adjoints,rules,invertible,factory,representation,product,parameters,
            no_generator_notation,nothing,nothing,nothing)
Algebra(generators,adjoints,rules,invertible,factory,representation,product,parameters,
        notation,ladder_basis,spin_basis) =
    Algebra(generators,adjoints,rules,invertible,factory,representation,product,parameters,
            notation,ladder_basis,spin_basis,nothing)

function build_algebra(inherited; families=(;), generators=(), adjoints=(;), rules=QAlgebraRules(),
    invertible_generators=(), family_factory=no_eigenfamily, representation=no_representation,
    product_rule=nothing, parameters=(;), generator_notation=no_generator_notation,
    ladder_basis=nothing, spin_basis=nothing, basis_targets=nothing, name=nothing, derived=(;),
    product_rules=(), commutation_rules=(), anticommutation_rules=(), inherited_templates=((), (), ()))
    names = Tuple(generators)
    all(n -> n isa Symbol, names) || throw(ArgumentError("generator names must be symbols"))
    allunique(names) || throw(ArgumentError("generator names must be unique"))
    pairs = (; adjoints...)
    all(n -> n in names, keys(pairs)) && all(n -> n in names, values(pairs)) ||
        throw(ArgumentError("adjoint pairs must refer to declared generators"))
    all(n -> get(pairs, pairs[n], nothing) === n, keys(pairs)) ||
        throw(ArgumentError("adjoint pairs must be involutive"))
    invertibles = Tuple(invertible_generators)
    all(n -> n in names, invertibles) ||
        throw(ArgumentError("invertible generators must be declared"))
    for basis in (ladder_basis,spin_basis)
        basis===nothing && continue
        basis isa NTuple{3,Symbol} && allunique(basis) && all(n->n in names,basis) ||
            throw(ArgumentError("a solver basis requires three distinct declared generators"))
    end
    basis_targets===nothing || (basis_targets isa Tuple{Vararg{Symbol}} && allunique(basis_targets)) ||
        throw(ArgumentError("basis_targets must be a tuple of distinct symbols"))
    families isa NamedTuple || throw(ArgumentError("families must be a named tuple"))
    name === nothing || name isa Symbol || throw(ArgumentError("algebra name must be a symbol"))
    derived isa NamedTuple || throw(ArgumentError("derived operators must be a named tuple"))
    isempty(intersect(names, keys(derived))) || throw(ArgumentError("derived operators cannot shadow generators"))
    all(builder -> !isempty(methods(builder)), values(derived)) ||
        throw(ArgumentError("derived operators require callable builders"))
    exact_templates = normalize_generator_rules(ProductRules, product_rules)
    comm_templates = normalize_generator_rules(CommutationRules, commutation_rules)
    anti_templates = normalize_generator_rules(AnticommutationRules, anticommutation_rules)
    exact = index_generator_rules(exact_templates, names, derived)
    brackets = index_generator_rules((comm_templates..., anti_templates...), names, derived;
        bracket=true, inherited)
    products = inherited
    if product_rule !== nothing || !isempty(exact) || !isempty(brackets)
        if product_rule !== nothing
            products = map(p -> p.callback === product_rule ? merge(p, (callback=nothing,)) : p, products)
            products = filter(p -> p.callback !== nothing || !isempty(p.exact) || !isempty(p.brackets), products)
        end
        products = (generator_rule_layer(product_rule, names; exact, brackets), products...)
    end
    generated = map(p -> generator_product_rule(p, products), products)
    installed = QAlgebraRules(rules.required, rules.constructor_rules,
                              (generated..., rules.simplify_rules...))
    primary = findfirst(p -> p.callback !== nothing, products)
    callback = primary === nothing ? nothing : products[primary].callback
    return Algebra(names,pairs,installed,invertibles,family_factory,representation,callback,parameters,
                   generator_notation,ladder_basis,spin_basis,basis_targets,families,rules,products,
                   name,derived,(exact_templates..., inherited_templates[1]...),
                   (comm_templates..., inherited_templates[2]...), (anti_templates..., inherited_templates[3]...))
end

Algebra(; kwargs...) = build_algebra((); kwargs...)

function with_fallback(child, parent)
    child === nothing && return parent
    return function (args...)
        result = child(args...)
        result === nothing ? parent(args...) : result
    end
end

"""
    Algebra(parent::Algebra; generators=(), adjoints=(;), families=(;), ...)

Extend a declaration without modifying the parent. Names are appended.
Child family and parameter entries override inherited entries. Child callbacks
can return `nothing` to delegate to inherited behavior.
"""
function Algebra(parent::Algebra; generators=(), adjoints=(;), families=(;),
                 invertible_generators=(), parameters=(;), rules=QAlgebraRules(),
                 family_factory=nothing, representation=nothing, generator_notation=nothing,
                 product_rule=nothing, ladder_basis=parent.ladder_basis,
                 spin_basis=parent.spin_basis, basis_targets=nothing, name=nothing, derived=(;),
                 product_rules=(), commutation_rules=(), anticommutation_rules=())
    derived isa NamedTuple || throw(ArgumentError("derived operators must be a named tuple"))
    families isa NamedTuple || throw(ArgumentError("families must be a named tuple"))
    base = parent.declared_rules
    combined = QAlgebraRules(Tuple(union(base.required, rules.required)),
                             (rules.constructor_rules..., base.constructor_rules...),
                             (rules.simplify_rules..., base.simplify_rules...))
    targets = parent.basis_targets
    if basis_targets !== nothing
        basis_targets isa Tuple{Vararg{Symbol}} && allunique(basis_targets) ||
            throw(ArgumentError("basis_targets must be a tuple of distinct symbols"))
        targets = Tuple(union(something(targets, (:ladder, :quadrature)), basis_targets))
    end
    params = isempty(parameters) ? parent.parameters : merge(parent.parameters, parameters)
    build_algebra(parent.products;
        generators=(parent.generators..., generators...),
        adjoints=merge(parent.adjoints, (; adjoints...)),
        families=merge(parent.families, families),
        name, derived=merge(parent.derived, derived), product_rules, commutation_rules, anticommutation_rules,
        inherited_templates=(parent.product_templates, parent.commutation_templates, parent.anticommutation_templates),
        invertible_generators=Tuple(union(parent.invertible_generators, invertible_generators)),
        parameters=params, rules=combined, product_rule, ladder_basis, spin_basis,
        basis_targets=targets, family_factory=with_fallback(family_factory, parent.family_factory),
        representation=with_fallback(representation, parent.representation),
        generator_notation=with_fallback(generator_notation, parent.generator_notation))
end

default_rules(a::Algebra) = a.rules

generators(a::Algebra) = a.generators
adjoints(a::Algebra) = a.adjoints
product_rules(a::Algebra) = a.product_templates
commutation_rules(a::Algebra) = a.commutation_templates
anticommutation_rules(a::Algebra) = a.anticommutation_templates
derived_operators(a::Algebra) = keys(a.derived)
family_names(a::Algebra) = keys(a.families)
parameters(a::Algebra) = a.parameters

function Base.show(io::IO, a::Algebra)
    print(io, "Algebra(")
    a.name === nothing || print(io, repr(a.name), ", ")
    print(io, "generators=", a.generators)
    isempty(a.derived) || print(io, ", derived=", keys(a.derived))
    isempty(a.families) || print(io, ", families=", keys(a.families))
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", a::Algebra)
    show(io, a)
    for (left, right) in pairs(a.adjoints)
        print(io, "\n  ", left, "' = ", right)
    end
    for template in (product_rules(a)..., commutation_rules(a)..., anticommutation_rules(a)...)
        for rule in template
            left, right = rule.left
            print(io, "\n  ")
            kind = rule_kind(template)
            if kind === :product
                print(io, left, " * ", right)
            elseif kind === :commutation
                print(io, "[", left, ", ", right, "]")
            else
                print(io, "{", left, ", ", right, "}")
            end
            print(io, " => ", rule.right)
        end
    end
end
