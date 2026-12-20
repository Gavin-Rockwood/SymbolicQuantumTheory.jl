@testset "ordinary operator assumptions" begin
    H = HilbertSpace(:H; dimension=2)
    K = HilbertSpace(:K; dimension=3)
    rho = operator(:rho, H; positive=true, unittrace=true)
    @test rho' == rho
    @test ishermitian(rho)
    @test collapse_scalars(tr(rho)) == 1
    @test collapse_scalars(tr(3rho)) == 3
    @test assumptions(rho).positive
    @test assumptions(rho) == assumptions(density(:rho, H))
    @test isoperator(density(:rho, H))
    @test !isequal(collapse_scalars(tr(operator(:unknown, H))), 1)
    positive = operator(:positive, H; positive=true)
    @test positive' == positive
    @test !assumptions(positive).unittrace
    unspecified = density(:unspecified, H; hermitian=false, positive=false, unittrace=false)
    @test unspecified' != unspecified
    @test !isequal(collapse_scalars(tr(unspecified)), 1)
    @test_throws ArgumentError operator(:rect; inputs=H, outputs=K, hermitian=true)
    @test_throws ArgumentError operator(:rect; inputs=H, outputs=K, positive=true)
    @test_throws ArgumentError operator(:rect; inputs=H, outputs=K, unittrace=true)
    psi = ket(:psi, H)
    @test assumptions(psi*psi').positive
    @test collapse_scalars(tr(psi*psi')) == 1
end
