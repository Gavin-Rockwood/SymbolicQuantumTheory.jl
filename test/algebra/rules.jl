@testset "native rules and scope" begin
 H=HilbertSpace(:H); K=HilbertSpace(:K); L=HilbertSpace(:L)
 A=operator(:A,H); B=operator(:B,H); C=operator(:C,H)
 r=@rule (~a * ~b) => (isequal(~a,A) && isequal(~b,B) ? C : nothing)
 ext=extended_algebra([H,K],QAlgebraRules(simplify_rules=[r]))
 @test simplify(A*B;extended_algebra=ext)==A*B
 ψ=ket(:ψ,K); η=ket(:η,H)
 @test simplify((A*B)*(η*ψ);extended_algebra=ext)==simplify(C*(η*ψ))
 @test simplify((A*B)*(ψ*adjoint(ψ));extended_algebra=ext)==C*(ψ*adjoint(ψ))
 @test K in scope(overlap(ψ,ket(:φ,K)))
 # A native predicate slot matches only operators.
 rp=@rule (~a::isoperator * ~b::isoperator) => (isequal(~a,A) && isequal(~b,B) ? C : nothing)
 @test simplify(A*B;extended_algebra=extended_algebra([H],[rp]))==C
 rules=QAlgebraRules(constructor_rules=[r])
 R=HilbertSpace(:R;algebra=Algebra(; rules))
 # Algebra owns native rules and constructor dispatch executes them.
 rr=@rule (~a * ~b) => (isequal(~a,~b) ? ~a : nothing)
 T=HilbertSpace(:T;algebra=Algebra(rules=QAlgebraRules(constructor_rules=[rr])))
 t=operator(:t,T); @test t*t==t
 re=@rule exp(~a) => ~a
 E=HilbertSpace(:E;algebra=Algebra(rules=QAlgebraRules(constructor_rules=[re])))
 e=operator(:e,E); @test exp(e)==e
 @test TermInterface.maketerm(QExpr,*,(A,B),nothing)==A*B
 one_rule=@rule (~a * ~b) => 1
 @test simplify(A*B;extended_algebra=extended_algebra([H],[one_rule]))==identityoperator(H)
 rect=operator(:R;inputs=H,outputs=K)
 zero_rule=@rule exp(~a) => 0
 @test simplify(exp(A);extended_algebra=extended_algebra([H],[zero_rule]))==zerooperator(H)
 bad_rule=@rule (~a * ~b) => 1
 @test_throws ArgumentError simplify(A*ket(:k,H);extended_algebra=extended_algebra([H],[bad_rule]))
 @test_throws ArgumentError overlap(A,B)
 zrule=@rule (~a * ~b) => 0
 @test simplify(rect*A;extended_algebra=extended_algebra([H,K],[zrule]))==zerooperator(signature(rect))
 φ=ket(:φ,K); z=overlap(ψ,φ)
 rdrop=@rule ~a => (isequal(~a,z*A) ? B : nothing)
 rnext=@rule ~a => (isequal(~a,B) ? C : nothing)
 frozen=extended_algebra([H,K],[rdrop,rnext])
 @test simplify(z*A;extended_algebra=frozen)==C
 @test simplify(B;extended_algebra=frozen)==B
 badsig=@rule (~a * ~b) => rect
 @test_throws ArgumentError simplify(A*B;extended_algebra=extended_algebra([H],[badsig]))
 @test_throws ArgumentError TermInterface.maketerm(QExpr,*,(A,B,C),nothing)
end
