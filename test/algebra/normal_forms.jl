@testset "analytic operator normal forms" begin
    H,K = HilbertSpace(:H),HilbertSpace(:K)
    A,B,C = (operator(s,H) for s in (:A,:B,:C))
    D = operator(:D,K)
    I = identityoperator(H)
    @test normalform((A*B)*C) == normalform(A*(B*C))
    @test normalform((A*B)*C-A*(B*C)) == zerooperator(H)
    @test normalform(A*B) != normalform(B*A)
    @test normalform((A+B)^2) == normalform(A^2+A*B+B*A+B^2)
    @test normalform(A*(B+C)*A) == normalform(A*B*A+A*C*A)
    @test normalform((A*B)^2) == normalform(A*B*A*B)
    @test normalform(A*A*A) == A^3
    @test normalform((A*D)*B) == normalform((A*B)*D)
    @test normalform(D*A) == normalform(A*D)
    for left in (A,B,C), right in (A,B,C)
        @test normalform((left*D)*right) == normalform((left*right)*D)
    end
    @test normalform(A;space=(H,K)) == normalform(A*identityoperator(K))
    @test signature(normalform(A-A;space=(H,K))) == Signature((H,K),(H,K))
    @test normalform(I;space=(H,K)) == identityoperator((H,K))
    @test_throws ArgumentError normalform(A;space=K)
    @test_throws ArgumentError normalform(ket(:ψ,H))
    @test_throws ArgumentError normalform(operator(:R;inputs=H,outputs=K))
    @test_throws ArgumentError normalform(A;max_steps=0)
    @test_throws ArgumentError normalform(A;max_terms=0)
    @test_throws ArgumentError normalform(A;max_depth=0)
    @test_throws ArgumentError normalform((A+B)^4;max_terms=2)
    @test_throws ArgumentError normalform((A+B)^4;max_steps=1)
    @variables α β
    @test normalform(α*(A+B)+β*A-α*B) == (α+β)*A
    for expr in ((A+B)^3, A*(B+C)*A, (A*D)*B, exp(A+B)*C)
        nf = normalform(expr)
        @test normalform(nf) == nf
        @test signature(nf) == signature(expr)
    end
    @test normalform(exp(A+B)) == exp(A+B)
    V=operator(:V,H;invertible=true)
    @test normalform(V^(-1)) == V^(-1)
    replace = @rule (~a * ~b) => (isequal(~a,B) && isequal(~b,C) ? A : nothing)
    ext = extended_algebra((H,K),[replace])
    @test normalform(A*(B*C);extended_algebra=ext) == normalform(A*(B*C))
    @test normalform(A*(B*C);space=(H,K),extended_algebra=ext) == normalform(A^2;space=(H,K))
    forward = @rule (~a * ~b) => (isequal(~a,A) && isequal(~b,B) ? B*A : nothing)
    reverse = @rule (~a * ~b) => (isequal(~a,B) && isequal(~b,A) ? A*B : nothing)
    @test_throws ArgumentError normalform(A*B;extended_algebra=extended_algebra(H,[forward,reverse]))
    growing = @rule (~a * ~b) => (isequal(~a,A) && isequal(~b,A) ? A^3 : nothing)
    @test_throws ArgumentError normalform(A^2;extended_algebra=extended_algebra(H,[growing]),max_depth=8)
    wrong_space = @rule (~a * ~b) => D
    @test_throws ArgumentError normalform(A*B;extended_algebra=extended_algebra(H,[wrong_space]))
    @test normalform(A*B;extended_algebra=extended_algebra(H,[@rule (~a * ~b) => 0])) == zerooperator(H)
    o = operators(ContinuousSpace(:normal_ordering))
    expr = (o.a+o.adag)^4
    @test normalform(normalform(expr)) == normalform(expr)
    before = (hash(expr),expr.args,signature(expr))
    normalform(expr)
    @test (hash(expr),expr.args,signature(expr)) == before
end
