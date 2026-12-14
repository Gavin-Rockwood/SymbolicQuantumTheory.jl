@testset "analytic operator normal forms" begin
    H,K = HilbertSpace(:H),HilbertSpace(:K)
    A,B,C = (operator(s,H) for s in (:A,:B,:C))
    D = operator(:D,K)
    I = identityoperator(H)
    @test expand((A*B)*C) == expand(A*(B*C))
    @test expand((A*B)*C-A*(B*C)) == zerooperator(H)
    @test expand(A*B) != expand(B*A)
    @test expand((A+B)^2) == expand(A^2+A*B+B*A+B^2)
    @test expand(A*(B+C)*A) == expand(A*B*A+A*C*A)
    @test expand((A*B)^2) == expand(A*B*A*B)
    @test expand(A*A*A) == A^3
    @test expand((A*D)*B) == expand((A*B)*D)
    @test expand(D*A) == expand(A*D)
    for left in (A,B,C), right in (A,B,C)
        @test expand((left*D)*right) == expand((left*right)*D)
    end
    @test expand(A;space=(H,K)) == expand(A*identityoperator(K))
    @test signature(expand(A-A;space=(H,K))) == Signature((H,K),(H,K))
    @test expand(I;space=(H,K)) == identityoperator((H,K))
    @test_throws ArgumentError expand(A;space=K)
    @test_throws ArgumentError expand(operator(:R;inputs=H,outputs=K))
    @test_throws ArgumentError expand(A;max_steps=0)
    @test_throws ArgumentError expand(A;max_terms=0)
    @test_throws ArgumentError expand(A;max_depth=0)
    @test_throws ArgumentError expand((A+B)^4;max_terms=2)
    @test_throws ArgumentError expand((A+B)^4;max_steps=1)
    @variables α β
    @test expand(α*(A+B)+β*A-α*B) == (α+β)*A
    for expr in ((A+B)^3, A*(B+C)*A, (A*D)*B, exp(A+B)*C)
        nf = expand(expr)
        @test expand(nf) == nf
        @test signature(nf) == signature(expr)
    end
    @test expand(exp(A+B)) == exp(A+B)
    target=(A+B)^2
    outer=(A+C)*target + cos(target)
    local_expansion=expand(target)
    @test expand(outer;at=target)==(A+C)*local_expansion + cos(local_expansion)
    @test expand(outer;at=target)!=expand(outer)
    @test expand(outer;at=D,max_steps=0)===outer
    @test_throws ArgumentError expand(outer;at=target,space=(H,K))
    @test_throws ArgumentError expand(outer;at=target,max_steps=0)
    @test expand(target;at=target)==local_expansion
    ctx=MapContext(:selected_expand;linear=true,dagger=true)
    object=MapObject(ctx,:O)
    M,N=morphism(:M,object,object),morphism(:N,object,object)
    typed_target=(M+N)^2
    @test expand(M*typed_target;at=typed_target)==M*expand(typed_target)
    @test_throws ArgumentError expand(M*typed_target;at=typed_target,space=MapObject(ctx,:other))
    V=operator(:V,H;invertible=true)
    @test expand(V^(-1)) == V^(-1)
    replace = @rule (~a * ~b) => (isequal(~a,B) && isequal(~b,C) ? A : nothing)
    ext = extended_algebra((H,K),[replace])
    @test expand(A*(B*C);extended_algebra=ext) == expand(A*(B*C))
    @test expand(A*(B*C);space=(H,K),extended_algebra=ext) == expand(A^2;space=(H,K))
    forward = @rule (~a * ~b) => (isequal(~a,A) && isequal(~b,B) ? B*A : nothing)
    reverse = @rule (~a * ~b) => (isequal(~a,B) && isequal(~b,A) ? A*B : nothing)
    @test_throws ArgumentError expand(A*B;extended_algebra=extended_algebra(H,[forward,reverse]))
    growing = @rule (~a * ~b) => (isequal(~a,A) && isequal(~b,A) ? A^3 : nothing)
    @test_throws ArgumentError expand(A^2;extended_algebra=extended_algebra(H,[growing]),max_depth=8)
    wrong_space = @rule (~a * ~b) => D
    @test_throws ArgumentError expand(A*B;extended_algebra=extended_algebra(H,[wrong_space]))
    @test expand(A*B;extended_algebra=extended_algebra(H,[@rule (~a * ~b) => 0])) == zerooperator(H)
    @test expand(cos(B*C);at=B*C,extended_algebra=extended_algebra(H,[replace]))==cos(A)
    o = operators(ContinuousSpace(:normal_ordering))
    expr = (o.a+o.adag)^4
    @test expand(expand(expr)) == expand(expr)
    before = (hash(expr),expr.args,signature(expr))
    expand(expr)
    @test (hash(expr),expr.args,signature(expr)) == before
end

@testset "ordered expansion on states" begin
    H,K = HilbertSpace(:H),HilbertSpace(:K)
    A,B = operator(:A,H),operator(:B,H)
    ψ,ϕ = ket(:ψ,H),ket(:ϕ,H)
    I = identityoperator(H)
    @test expand(ψ) == ψ
    @test expand(ψ') == ψ'
    @test expand((A+B)^2*ψ) == A^2*ψ+(A*B)*ψ+(B*A)*ψ+B^2*ψ
    @test expand((A*B)*ψ) == expand(A*(B*ψ))
    @test expand((A*B)*ψ) != expand((B*A)*ψ)
    @test expand((A*B)*ψ-A*(B*ψ)) == zerooperator(signature(ψ))
    @test expand(ψ'*(A*B)-(ψ'*A)*B) == zerooperator(signature(ψ'))
    @test expand((I+A)*(ψ+ϕ);space=H) == ψ+ϕ+A*ψ+A*ϕ
    @test_throws ArgumentError expand(A*ψ;space=K)
    @test_throws ArgumentError expand(A*ψ;space=(H,K))
    @test_throws ArgumentError commutator(A,ψ)

    h = ContinuousSpace(:oscillator_actions)
    o = operators(h)
    v,n₂ = fock_state(h,0),fock_state(h,2)
    root2 = sqrt(Num(2))
    @test expand(o.adag^2*v) == root2*n₂
    @test expand(v'*o.a^2) == root2*n₂'
    @test expand(o.a^2*fock_state(h,1)) == zerooperator(signature(v))
    @test expand((o.a*o.adag-o.adag*o.a)*v) == v
    @test expand((o.a+o.adag)^2*v) == v+root2*n₂
end
