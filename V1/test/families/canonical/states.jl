@testset "canonical state families" begin
 H=ContinuousSpace(:oscillator); o=operators(H); f=eigenfamily(H,:number)
 @test f==eigenfamily(H,:number)
 @test fock_state(H,2)==ket(f,2)
 @test normalization_convention(f) isa UnitNorm
 @test normalization_convention(position_state(H,0)) isa DeltaNormalized
 @test normalization(position_state(H,0))===false
 @test_throws ArgumentError position_state(H,0;normalized=true)
 @test collapse_scalars(overlap(fock_state(H,2),fock_state(H,3)))==0
 @test collapse_scalars(overlap(fock_state(H,21),coherent_state(H,1))) isa Number
 @test collapse_scalars(overlap(fock_state(H,2),fock_state(H,2)))==1
 @variables ν μ q α β
 @test isequal(collapse_scalars(overlap(fock_state(H,ν),fock_state(H,μ))),delta(ν,μ))
 @test !isequal(collapse_scalars(overlap(position_state(H,q),position_state(H,q))),1)
 @test simplify(o.x*position_state(H,q))==q*position_state(H,q)
 @test simplify(o.p*momentum_state(H,q))==q*momentum_state(H,q)
 @test simplify(o.a*fock_state(H,0))==zerooperator(signature(fock_state(H,0)))
 @test simplify(o.a*fock_state(H,1))==fock_state(H,0)
 @test simplify(o.adag*fock_state(H,0))==fock_state(H,1)
 @test simplify(o.adag^2*fock_state(H,0))==sqrt(Num(2))*fock_state(H,2)
 @test simplify(fock_state(H,0)'*o.a^2)==sqrt(Num(2))*fock_state(H,2)'
 @test simplify(o.a^2*fock_state(H,1))==zerooperator(signature(fock_state(H,0)))
 @test simplify((o.a+o.adag)^2*fock_state(H,0))==(o.a+o.adag)^2*fock_state(H,0)
 @test simplify(o.a*fock_state(H,ν))==o.a*fock_state(H,ν)
 @test simplify(substitute(o.a*fock_state(H,ν),Dict(ν=>0)))==zerooperator(signature(fock_state(H,0)))
 @test simplify(o.n*fock_state(H,ν))==ν*fock_state(H,ν)
 @test_throws ArgumentError fock_state(H,-1)
 @test_throws ArgumentError fock_state(H,1//2)
 @test_throws ArgumentError position_state(H,im)
 @test_throws ArgumentError momentum_state(H,Inf)
 @test_throws ArgumentError coherent_state(H,NaN)
 @test_throws ArgumentError substitute(fock_state(H,ν),Dict(ν=>-1))
 @test_throws ArgumentError substitute(position_state(H,q),Dict(q=>im))
 c=coherent_state(H,α); d=coherent_state(H,β)
 @test collapse_scalars(overlap(c,c))==1
 @test isequal(Symbolics.simplify(collapse_scalars(overlap(c,d))-exp(-conj(α)*α/2-conj(β)*β/2+conj(α)*β)),0)
 @test isequal(Symbolics.simplify(conj(collapse_scalars(overlap(c,d)))-collapse_scalars(overlap(d,c))),0)
 @test simplify(o.a*c)==α*c
 @test simplify(c'*o.adag)==conj(α)*c'
 @test simplify(o.adag*c)==o.adag*c
 @test isequal(collapse_scalars(expectation(o.n,c)),conj(α)*α)
 @test isequal(collapse_scalars(expectation(o.x,c)),(α+conj(α))/sqrt(Symbolics.Num(2)))
 @test isequal(collapse_scalars(expectation(o.p,c)),(α-conj(α))/(im*sqrt(Symbolics.Num(2))))
 @test isequal(collapse_scalars(expectation(to_ladder(o.n),c)),collapse_scalars(expectation(o.n,c)))
 @test isequal(collapse_scalars(expectation(to_ladder(o.x),c)),collapse_scalars(expectation(o.x,c)))
 @test isequal(conj(overlap(fock_state(H,2),c)),overlap(c,fock_state(H,2)))
 @variables u v s t
 complexc=coherent_state(H,u+im*v); complexd=coherent_state(H,s+im*t)
 @test isequal(conj(collapse_scalars(overlap(complexc,complexd))),collapse_scalars(overlap(complexd,complexc)))
 @test isequal(Symbolics.simplify(collapse_scalars(overlap(complexc,complexd))-exp(-conj(u+im*v)*(u+im*v)/2-conj(s+im*t)*(s+im*t)/2+conj(u+im*v)*(s+im*t))),0)
 @test !isequal(collapse_scalars(overlap(position_state(H,q),c)),0)
 @test !isequal(collapse_scalars(expectation(o.x,position_state(H,q))),q)
 @test !isequal(collapse_scalars(overlap(fock_state(H,0;normalized=false),fock_state(H,0;normalized=false))),1)
 @test !isequal(collapse_scalars(overlap(coherent_state(H,α;normalized=false),coherent_state(H,α;normalized=false))),1)
 generic=EigenFamily(H,:generic)
 @test collapse_scalars(overlap(ket(generic,1,2),c)) isa Complex{Num}
 @test_throws ArgumentError expectation(identityoperator(ContinuousSpace(:foreign)),c)
 labeled=modeoperators(H,1)
 @test to_quadrature(labeled.a)==labeled.a
 @test simplify(labeled.a*fock_state(H,1))==labeled.a*fock_state(H,1)
 @test isequal(Symbolics.simplify(collapse_scalars(expectation(to_quadrature(o.n),c))-collapse_scalars(expectation(o.n,c))),0)
end

@testset "continuous overlap delta arguments" begin
    H=ContinuousSpace(:delta_arguments)
    @variables q r p
    position=position_state(H,q)
    momentum=momentum_state(H,p)
    dx=normalization_convention(position).measure
    dp=normalization_convention(momentum).measure
    position_self=position'*position
    momentum_self=momentum'*momentum
    @test repr(collapse_scalars(position_self))=="δ(0)"
    @test repr(collapse_scalars(momentum_self))=="δ(0)"
    @test isequal(simplify(simplify(position_self)),simplify(position_self))
    @test isequal(simplify(simplify(momentum_self)),simplify(momentum_self))
    @test isequal(collapse_scalars(position_self),delta(0,0,dx))
    @test isequal(collapse_scalars(momentum_self),delta(0,0,dp))
    @test !isequal(position_self,momentum_self)
    @test !isequal(position_self,0) && !isequal(position_self,1)
    @test occursin(raw"\delta\left(0\right)",repr(MIME"text/latex"(),collapse_scalars(position_self)))

    distinct=position'*position_state(H,r)
    @test repr(collapse_scalars(distinct))=="δ(q - r)"
    @test isequal(substitute(distinct,Dict(r=>q)),position_self)
    @test isequal(collapse_scalars(substitute(distinct,Dict(q=>2,r=>1))),delta(1,0,dx))
    @test !isequal(simplify(delta(1,0,dx)),0)
    @test !isequal(position'*momentum,position_self)
    @test delta(0,0,CountingMeasure(0:1))==1
end
