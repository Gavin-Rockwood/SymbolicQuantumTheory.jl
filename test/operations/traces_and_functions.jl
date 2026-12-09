@testset "trace, density, powers, formal operations" begin
 H=HilbertSpace(:H;dimension=2); K=HilbertSpace(:K;dimension=3)
 A=operator(:A,H); B=operator(:B,H;invertible=true)
 @test tr(identityoperator((H,K)))==6
 @test partialtrace(identityoperator((H,K)),[H])==2identityoperator(K)
 @test_throws ArgumentError partialtrace(identityoperator(FockSpace(H)),[H])
 ρ=density(:ρ,H)
 @test ishermitian(ρ)
 @test assumptions(ρ).positive
 @test tr(ρ)==1
 rawρ=density(:raw,H;hermitian=false,positive=false); @test adjoint(rawρ)!=rawρ
 @test partialtrace(zerooperator((H,K)),[H])==zerooperator(K)
 @test adjoint(density(:raw,H;hermitian=false,positive=false))!=density(:other,H;hermitian=false,positive=false)
 @test A^0==identityoperator(H)
 @test A^1==A
 @test_throws ArgumentError A^(-1)
 @test (B^(-1)).op===:power
 @test exp(zerooperator(H))==identityoperator(H)
 @test adjoint(exp(A))==exp(adjoint(A))
 @test adjoint(A^3)==adjoint(A)^3
 @test_throws ArgumentError ket(:ψ,H)^0
 T=operator(:T;inputs=(H,K),outputs=(H,K))
 p=partialtrace(T,[H]); @test p.op===:partialtrace
 @test signature(p)==Signature(K,K)
 @test substitute(p,Dict(T=>identityoperator((H,K))))==2identityoperator(K)
end
