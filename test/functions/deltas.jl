import SpecialFunctions
using Latexify: latexify

@testset "public symbolic deltas" begin
    @variables q p
    dx,dp=ContinuousMeasure(:dx),ContinuousMeasure(:dp)
    dirac=DiracDelta(q-p)
    omega=Symbolics.unwrap(dirac)
    @test operation(omega)===DiracDelta
    @test isequal(Symbolics.wrap(arguments(omega)[1]),q-p)
    @test isequal(Symbolics.value(Symbolics.wrap(arguments(omega)[2])),dx)
    @test isequal(DiracDelta(q-q),DiracDelta(0))
    @test !isequal(DiracDelta(0),0) && !isequal(DiracDelta(2),0)
    @test !isequal(DiracDelta(0;measure=dp),DiracDelta(0;measure=dx))
    @test repr(DiracDelta(0))=="δ(0)"
    @test String(latexify(DiracDelta(0);env=:raw))==raw"\delta\left(0\right)"
    @test isequal(delta(q,p,dx),dirac)
    @test !isequal(delta((q,p),(p,q),dx),0) # opaque nonscalar coordinate pair
    @test_throws ArgumentError DiracDelta(q;order=-1)

    shifted=DiracDelta(q^2-p;measure=dp)
    fixed=DiracDelta(0;measure=dp)
    points=Dict(q=>2,p=>4)
    @test isequal(substitute(shifted,points),fixed)
    @test isequal(Symbolics.substitute(shifted,points),fixed)
    @test isequal(Symbolics.substitute(shifted,points;fold=Val(true)),fixed)
    @test isequal(Symbolics.simplify(fixed),fixed)
    @test isequal(differentiate(fixed,q),0)
    first=DiracDelta(q^2-p;measure=dp,order=1)
    second=DiracDelta(q^2-p;measure=dp,order=2)
    @test isequal(differentiate(shifted,q),2q*first)
    @test isequal(differentiate(shifted,p),-first)
    @test isequal(differentiate(differentiate(shifted,q),q),2first+4q^2*second)
    @test isequal(Symbolics.expand_derivatives(Symbolics.Differential(q)(shifted)),2q*first)
    @test occursin(raw"\delta'\left(",String(latexify(first;env=:raw)))
    @test occursin(raw"\delta^{(2)}\left(",String(latexify(second;env=:raw)))

    k=KroneckerDelta(q,p)
    @test operation(Symbolics.unwrap(k))===KroneckerDelta
    @test String(latexify(k;env=:raw))==raw"\delta_{q,p}"
    @test KroneckerDelta(1,2)==0
    @test KroneckerDelta(1,1)==1
    @test KroneckerDelta(Num(1),Num(2))==0
    @test KroneckerDelta(q,q)==1
    @test isequal(substitute(k,Dict(p=>q)),1)
    @test isequal(Symbolics.substitute(k,Dict(q=>1,p=>2);fold=Val(true)),0)
    @test operation(Symbolics.unwrap(Symbolics.substitute(k,Dict(q=>1,p=>2))))===KroneckerDelta
    @test operation(Symbolics.unwrap(differentiate(k,q))) isa Symbolics.Differential
    count=CountingMeasure(1:3)
    i,j=Index(:i,count),Index(:j,count)
    @test isequal(KroneckerDelta(i,j),delta(i,j))
    @test !isequal(KroneckerDelta(q,p;measure=count),k)
    @test_throws ArgumentError KroneckerDelta(Index(:x,dx),Index(:y,dx))
end

@testset "SpecialFunctions through Symbolics" begin
    @variables x
    @test operation(Symbolics.unwrap(SpecialFunctions.gamma(x)))===SpecialFunctions.gamma
    @test isequal(differentiate(SpecialFunctions.gamma(x),x),SpecialFunctions.gamma(x)*SpecialFunctions.digamma(x))
    @test isequal(differentiate(SpecialFunctions.besselj0(2x),x),-2*SpecialFunctions.besselj1(2x))
end

@testset "upright digamma in quantum LaTeX display" begin
    @variables q
    tex(x)=String(latexify(x;env=:raw))
    dg=SpecialFunctions.digamma(q)
    @test tex(QuantumDisplay(dg))==raw"\operatorname{digamma}\left(q\right)"
    @test !occursin(raw"\operatorname{digamma}",tex(dg))
    @test repr(QuantumDisplay(dg))==repr(dg)
    expr=differentiate(SpecialFunctions.gamma(q),q)
    rendered=tex(QuantumDisplay(expr))
    @test occursin(raw"\operatorname{digamma}",rendered)
    @test occursin(raw"\Gamma",rendered)
    A=operator(:A,HilbertSpace(:digamma_display))
    @test occursin(raw"\operatorname{digamma}",tex(dg*A))
    @test !occursin(raw"\operatorname{digamma}",tex(expr))
end
