include("boson.jl")
include("quadratures.jl")
include("states.jl")
include("expectations.jl")

"""One oscillator mode with ladder generators and dimensionless quadratures."""
function oscillator_algebra()
    Algebra(;generators=(:a,:adag,:n,:x,:p),adjoints=(a=:adag,adag=:a,n=:n,x=:x,p=:p),
        product_rule=oscillator_product,family_factory=oscillator_family,
        families=(number=h -> oscillator_family(h, :number),
                  coherent=h -> oscillator_family(h, :coherent),),
        representation=oscillator_representation,basis_targets=(:ladder,:quadrature),
        generator_notation=boson_notation,ladder_basis=(:a,:adag,:n))
end
function oscillator_product(a,b)
    same_algebra_generators(a,b,oscillator_product) || return nothing
    result=quadrature_product(a,b)
    result===nothing ? ladder_product(a,b) : result
end
