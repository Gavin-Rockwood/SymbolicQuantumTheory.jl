@testset "normalization, identity, and signatures" begin
 H=HilbertSpace(:H;dimension=2); K=HilbertSpace(:K)
 A=operator(:A,H); B=operator(:A,H); ψ=ket(:ψ,H); χ=ket(:χ,K)
 @test A!=B
 @test A+B==B+A
 @test 2A+3A==5A
 @test A/3==(1//3)*A
 @test A/(3im)==(-im//3)*A
 @test (A-A).op===:zero
 @test signature(A-A)==signature(A)
 @test (A-A)*ψ==zerooperator(signature(ψ))
 @test identityoperator(H)*(ψ*χ)==ψ*χ
 @test IDENTITY*A==A
 @test A+2==A+2identityoperator(H)
 @test IDENTITY+IDENTITY==2IDENTITY
 @test 2IDENTITY+A==A+2identityoperator(H)
 foreign=operator(:foreign,K); @test (A-A)+foreign==foreign
 @test_throws ArgumentError ψ+1
 @test_throws ArgumentError operator(:R;inputs=H,outputs=K)+1
 @test adjoint(2im*A)==-2im*adjoint(A)
 @test adjoint(adjoint(A))==A
 @test adjoint(A*B)==adjoint(B)*adjoint(A)
 @test_throws ArgumentError transpose(A)
end
