import SymbolicUtils

function has_floating_coefficient(x)
    x isa AbstractFloat && return true
    x isa Complex && return has_floating_coefficient(real(x)) || has_floating_coefficient(imag(x))
    x isa QExpr && return any(has_floating_coefficient,x.args)
    node=Symbolics.unwrap(x)
    node isa SymbolicUtils.BasicSymbolic || return false
    if SymbolicUtils.isconst(node)
        return has_floating_coefficient(SymbolicUtils.unwrap_const(node))
    end
    TermInterface.iscall(node) && any(has_floating_coefficient,TermInterface.arguments(node))
end

@testset "exact fractional powers in scalar coefficients" begin
    @variables x y s
    H=HilbertSpace(:exact_coefficients)
    A,B=(operator(name,H) for name in (:A,:B))
    root=(2x/y)^(1//4)
    rel=substitute(s*A,Dict(s=>root))
    @test !has_floating_coefficient(rel)
    @test expand(rel)==root*A
    @test simplify(rel)==root*A
    @test !has_floating_coefficient(expand((root*A)^2))
    @test expand((root*A)^4)==(2x/y)*A^4
    @test !has_floating_coefficient(root*A+root*A)
    @test !has_floating_coefficient(SymbolicQuantumTheory.rational_scalar(1/root+x))
    @test !has_floating_coefficient(expand((sqrt(sqrt(2x/y))*A)^2))
    @test has_floating_coefficient(expand(((2.0x/y)^(1//4))*A))
    @test isequal(SymbolicQuantumTheory.rational_scalar((x^2-y^2)/(x-y)),x+y)

    # Charge Hamiltonian with the phase scale inserted after selecting the
    # cosine. Its fourth-order expansion retains exact numerical constants.
    osc=operators(ContinuousSpace(:exact_duffing))
    a,ad,n=osc.a,osc.adag,osc.n
    potential=cos(s*(a+ad))
    ladder=4x*(im*(ad-a)/(2s))^2-y*potential
    taylor=power_series(ladder;at=potential,order=4)
    series=simplify(expand(substitute(taylor,Dict(s=>root))))
    @test isempty(find(series,cos))
    @test !has_floating_coefficient(series)
    @test !has_floating_coefficient(set_zero(series,a,ad;order=2))
    scaled=substitute(ladder,Dict(s=>root))
    @test isempty(find(expand(power_series(scaled;at=only(find(scaled,cos)),order=4)),cos))
end
