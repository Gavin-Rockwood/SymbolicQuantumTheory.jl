@testset "angular states and constraints" begin
 H=HilbertSpace(:J;algebra=angular_momentum_algebra()); o=operators(H); f=eigenfamily(H,:angular_momentum)
 @test f==eigenfamily(H,:angular_momentum)
 k=ket(f,1//2,-1//2)
 @test simplify(o.Jz*k)==(-hbar/2)*k
 @test simplify(o.J2*k)==(3hbar^2/4)*k
 @test simplify(o.Jplus*k)==hbar*ket(f,1//2,1//2)
 @test simplify(o.Jz*o.Jplus)==o.Jplus*(o.Jz+hbar*identityoperator(H))
 @test simplify(o.Jplus*ket(f,1//2,1//2))==zerooperator(signature(k))
 @test_throws ArgumentError ket(f,1//3,0)
 @test_throws ArgumentError ket(f,1,1//2)
 @test_throws ArgumentError ket(f,im,0)
 Ho=HilbertSpace(:L;algebra=angular_momentum_algebra(orbital=true))
 @test_throws ArgumentError ket(eigenfamily(Ho,:angular_momentum),1//2,1//2)
 @variables j m
 sk=ket(f,j,m)
 @test substitute(sk,Dict(j=>1,m=>0))==ket(f,1,0)
 @test_throws ArgumentError substitute(sk,Dict(j=>1,m=>2))
 @test simplify(exp(o.Jz)*k)==exp(-hbar/2)*k
 @test isequal(Symbolics.simplify(simplify(o.Jz^2*k).args[1]-hbar^2/4),0)
 @test simplify((o.J2+o.Jz)*k)==(3hbar^2/4-hbar/2)*k
 @test simplify(exp(o.Jz^2)*k)==exp((1//4)*hbar^2)*k
end
