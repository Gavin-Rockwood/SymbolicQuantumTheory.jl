@testset "trace, density, powers, formal operations" begin
 H=HilbertSpace(:H;dimension=2); K=HilbertSpace(:K;dimension=3)
 A=operator(:A,H); B=operator(:B,H;invertible=true)
 @test collapse_scalars(tr(identityoperator((H,K))))==6
 @test partialtrace(identityoperator((H,K)),[H])==2identityoperator(K)
 @test_throws ArgumentError partialtrace(identityoperator(FockSpace(H)),[H])
 ρ=density(:ρ,H)
 @test ishermitian(ρ)
 @test assumptions(ρ).positive
 @test collapse_scalars(tr(ρ))==1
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

@testset "formal exponential inverses" begin
    H=HilbertSpace(:formal_exp)
    A=operator(:A,H)
    B=operator(:B,H)
    R=operator(:R,H;hermitian=true)
    C=MapContext(:formal_exp;linear=true,dagger=true)
    X,Y=(MapObject(C,n) for n in (:X,:Y))
    M=morphism(:M,X,X)
    N=morphism(:N,X,X)
    S=morphism(:S,X,X;selfadjoint=true)

    for (a,b,r,id) in ((A,B,R,identityoperator(H)),(M,N,S,identitymap(X)))
        u=exp(a)
        @test inv(u)==u^(-1)==exp(-a)
        @test u^(-2)==exp(-2a)
        @test signature(inv(u))==signature(u)
        @test simplify(u*inv(u))==id
        @test simplify(inv(u)*u)==id
        @test simplify(exp(a+b)*exp(-(a+b)))==id
        @test simplify(exp(-(a+b))*exp(a+b))==id
        @test inv(exp(0*a))==id
        @test adjoint(u)!=inv(u)
        @test simplify(adjoint(u)*u)!=id
        unitary=exp(im*r)
        @test adjoint(unitary)==inv(unitary)
        @test simplify(adjoint(unitary)*unitary)==id
        @test simplify(u*exp(b))==u*exp(b)
        @test simplify(exp(a+b))==exp(a+b)
    end
    @test_throws ArgumentError exp(morphism(:F,X,Y))
    @test_throws ArgumentError inv(morphism(:G,X,X))
    @test_throws ArgumentError exp(ket(:ψ,H))
    @test adjoint(cos(M))==cos(adjoint(M))
    @test substitute(sin(M),Dict(M=>N))==sin(N)
    @test_throws ArgumentError sin(morphism(:F,X,Y))
    @test startswith(repr(MIME"text/latex"(),exp(M)),"\$\$ e^{")
end
