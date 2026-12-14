@testset "builtins" begin
 H=HilbertSpace(:spin;dimension=2,algebra=pauli_algebra()); p=operators(H)
 @test operators(H).sx==p.sx
 @test p.sx*p.sx==identityoperator(H)
 @test simplify(p.sx*p.sy)==im*p.sz
 @test simplify(p.sy*p.sx)==-im*p.sz
 @test operator(:sx,H)*operator(:sx,H)!=identityoperator(H)
 F=FockSpace(H); b=operators(F)
 @test simplify(b.adag*b.a)==b.n
 @test simplify(b.a*b.adag)==b.n+identityoperator(F)
 @test adjoint(b.a)==b.adag
 @test simplify(b.n*b.a)==b.a*(b.n-identityoperator(F))
 @test isempty(operators(FockSpace(H;statistics=:fermion)))
 @test signature(modeoperators(F,1).a)==signature(modeoperators(F,2).a)==Signature(F,F)
end
