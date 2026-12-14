"""
    Algebra(; generators=(), adjoints=(;), rules=QAlgebraRules(),
            invertible_generators=(), family_factory=no_eigenfamily,
            representation=no_representation, product_rule=nothing, parameters=(;),
            generator_notation=no_generator_notation, ladder_basis=nothing, spin_basis=nothing,
            basis_targets=nothing)

Declare a symbolic algebra. Generator names and adjoint pairs are explicit;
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

function Algebra(; generators=(), adjoints=(;), rules=QAlgebraRules(),
    invertible_generators=(), family_factory=no_eigenfamily, representation=no_representation,
    product_rule=nothing, parameters=(;), generator_notation=no_generator_notation,
    ladder_basis=nothing, spin_basis=nothing, basis_targets=nothing)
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
    if product_rule !== nothing
        product = generator_product_rule(product_rule)
        rules = QAlgebraRules(rules.required, rules.constructor_rules,
                              (product, rules.simplify_rules...))
    end
    return Algebra(names,pairs,rules,invertibles,family_factory,representation,product_rule,parameters,
                   generator_notation,ladder_basis,spin_basis,basis_targets)
end

default_rules(a::Algebra) = a.rules
