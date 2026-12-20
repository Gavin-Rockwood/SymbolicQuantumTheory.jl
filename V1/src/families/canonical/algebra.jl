"""Construct the single-degree-of-freedom canonical algebra."""
function canonical_algebra()
    return Algebra(; generators=(:a, :adag, :n, :x, :p),
        adjoints=(a=:adag, adag=:a, n=:n, x=:x, p=:p),
        product_rule=canonical_product, family_factory=canonical_family,
        families=(number=h -> canonical_family(h, :number),
                  coherent=h -> canonical_family(h, :coherent),
                  position=h -> canonical_family(h, :position),
                  momentum=h -> canonical_family(h, :momentum),),
        representation=oscillator_representation,basis_targets=(:ladder,:quadrature),
        generator_notation=boson_notation,ladder_basis=(:a,:adag,:n))
end

function canonical_product(a,b)
    same_algebra_generators(a, b, canonical_product) || return nothing
    special = quadrature_product(a, b)
    return special === nothing ? ladder_product(a, b) : special
end

