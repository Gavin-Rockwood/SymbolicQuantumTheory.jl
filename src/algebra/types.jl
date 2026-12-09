"""
    Algebra(; generators=(), adjoints=(;), rules=QAlgebraRules(),
            invertible_generators=(), family_factory=no_eigenfamily,
            representation=no_representation, product_rule=nothing, parameters=(;))

Declare a symbolic algebra. Generator names and adjoint pairs are explicit;
undeclared adjoints remain formal. Rules use the same validated rewriting path
for custom and built-in algebras. Optional callbacks provide state families and
representation conversions. `product_rule(a, b)` returns a replacement or
`nothing`; it is installed as a native simplify rule and only receives declared
generators on the same space whose algebra owns that callback. Adjoint mappings
must be involutive. Callbacks and parameter values must be pure/immutable.
"""
struct Algebra{F,R,G,P}
    generators::Tuple
    adjoints::NamedTuple
    rules::QAlgebraRules
    invertible_generators::Tuple
    family_factory::F
    representation::R
    product_rule::G
    parameters::P
end

no_eigenfamily(h, name) = throw(ArgumentError("no default family $name on this algebra"))
no_representation(x, target) = nothing

function Algebra(; generators=(), adjoints=(;), rules=QAlgebraRules(),
    invertible_generators=(), family_factory=no_eigenfamily,
    representation=no_representation, product_rule=nothing, parameters=(;))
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
    if product_rule !== nothing
        product = generator_product_rule(product_rule)
        rules = QAlgebraRules(rules.required, rules.constructor_rules,
                              (product, rules.simplify_rules...))
    end
    return Algebra(names, pairs, rules, invertibles, family_factory, representation, product_rule, parameters)
end

default_rules(a::Algebra) = a.rules
