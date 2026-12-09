@testset "canonical state families" begin
 H=ContinuousSpace(:oscillator); o=operators(H); f=eigenfamily(H,:number)
 @test f==eigenfamily(H,:number)
 @test fock_state(H,2)==ket(f,2)
 @test normalization_convention(f) isa UnitNorm
 @test normalization_convention(position_state(H,0)) isa DeltaNormalized
 @test normalization(position_state(H,0))===false
 @test_throws ArgumentError position_state(H,0;normalized=true)
 @test overlap(fock_state(H,2),fock_state(H,3))==0
 @test overlap(fock_state(H,21),coherent_state(H,1)) isa Number
 @test overlap(fock_state(H,2),fock_state(H,2))==1
 @variables ν μ q α β
 @test isequal(overlap(fock_state(H,ν),fock_state(H,μ)),delta(ν,μ))
 @test !isequal(overlap(position_state(H,q),position_state(H,q)),1)
 @test simplify(o.x*position_state(H,q))==q*position_state(H,q)
 @test simplify(o.p*momentum_state(H,q))==q*momentum_state(H,q)
 @test simplify(o.a*fock_state(H,0))==zerooperator(signature(fock_state(H,0)))
 @test simplify(o.a*fock_state(H,1))==fock_state(H,0)
 @test simplify(o.adag*fock_state(H,0))==fock_state(H,1)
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
 @test overlap(c,c)==1
 @test isequal(Symbolics.simplify(overlap(c,d)-exp(-conj(α)*α/2-conj(β)*β/2+conj(α)*β)),0)
 @test isequal(Symbolics.simplify(conj(overlap(c,d))-overlap(d,c)),0)
 @test simplify(o.a*c)==α*c
 @test simplify(c'*o.adag)==conj(α)*c'
 @test simplify(o.adag*c)==o.adag*c
 @test isequal(expectation(o.n,c),conj(α)*α)
 @test isequal(expectation(o.x,c),(α+conj(α))/sqrt(Symbolics.Num(2)))
 @test isequal(expectation(o.p,c),(α-conj(α))/(im*sqrt(Symbolics.Num(2))))
 @test isequal(expectation(to_ladder(o.n),c),expectation(o.n,c))
 @test isequal(expectation(to_ladder(o.x),c),expectation(o.x,c))
 @test isequal(conj(overlap(fock_state(H,2),c)),overlap(c,fock_state(H,2)))
 @variables u v s t
 complexc=coherent_state(H,u+im*v); complexd=coherent_state(H,s+im*t)
 @test isequal(conj(overlap(complexc,complexd)),overlap(complexd,complexc))
 @test isequal(Symbolics.simplify(overlap(complexc,complexd)-exp(-conj(u+im*v)*(u+im*v)/2-conj(s+im*t)*(s+im*t)/2+conj(u+im*v)*(s+im*t))),0)
 @test !isequal(overlap(position_state(H,q),c),0)
 @test !isequal(expectation(o.x,position_state(H,q)),q)
 @test !isequal(overlap(fock_state(H,0;normalized=false),fock_state(H,0;normalized=false)),1)
 @test !isequal(overlap(coherent_state(H,α;normalized=false),coherent_state(H,α;normalized=false)),1)
 generic=EigenFamily(H,:generic)
 @test overlap(ket(generic,1,2),c) isa Complex{Num}
 @test_throws ArgumentError expectation(identityoperator(ContinuousSpace(:foreign)),c)
 labeled=modeoperators(H,1)
 @test to_quadrature(labeled.a)==labeled.a
 @test simplify(labeled.a*fock_state(H,1))==labeled.a*fock_state(H,1)
 @test isequal(Symbolics.simplify(expectation(to_quadrature(o.n),c)-expectation(o.n,c)),0)
end
