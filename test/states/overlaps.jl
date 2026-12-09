@testset "states and native scalar bridge" begin
 H=HilbertSpace(:H); K=HilbertSpace(:K)
 ψ=ket(:ψ,H); φ=ket(:φ,H); χ=ket(:χ,K)
 @test adjoint(ψ)*ψ==1
 z=adjoint(ψ)*φ
 @test z isa Complex{Num}
 @test isequal(simplify(conj(z)),adjoint(φ)*ψ)
 # Each direction unwraps to its own complex-valued overlap call, independent
 # of UUID or structural ordering. Conjugation is reduced by an algebraic rule.
 for (a,b) in ((ψ,φ),(φ,ψ))
     value=overlap(a,b)
     term=Symbolics.unwrap(value)
     @test TermInterface.operation(term) === SymbolicQuantumTheory.qoverlap
     @test Tuple(SymbolicQuantumTheory.display_operand.(TermInterface.arguments(term))) == (a,b)
     @test Symbolics.symtype(term) <: Complex
     @test isequal(simplify(conj(value)),overlap(b,a))
 end
 @test H in scope(z)
 @test adjoint(2im*ψ)*(2im*ψ)==4
 @variables r s
 c=r+im*s
 @test isequal(Symbolics.simplify(adjoint(c*ψ)*(c*ψ)-conj(c)*c),0)
 A=operator(:A,H)
 @test simplify(conj(z)*A) == overlap(φ,ψ)*A
 @test adjoint(A*ψ)*(A*φ) isa Complex{Num}
 p1=ket(:same,H); p2=ket(:same,H)
 @test isequal(simplify(conj(overlap(A*p1,A*p2))),overlap(A*p2,A*p1))
 @test assumptions((ψ*χ)*adjoint(ψ*χ)).unittrace
 @test !isequal(adjoint(ket(:u,H;normalized=false))*ket(:v,H),1)
 @test (ψ*adjoint(ψ))*(ψ*χ)==ψ*χ
 @test ψ*(adjoint(ψ)*(ψ*χ))==ψ*χ
 u=ket(:u,H); v=ket(:v,H)
 @test (ψ*adjoint(φ))*(u*adjoint(v))==overlap(φ,u)*(ψ*adjoint(v))
 @test isequal(tr(ψ*adjoint(φ)),overlap(φ,ψ))
 @test tr(ψ*adjoint(ψ))==1
 @test adjoint(ψ*χ)*(ψ*χ)==1
 @test tr((ψ*χ)*adjoint(ψ*χ))==1
 @test partialtrace((ψ*χ)*adjoint(ψ*χ),[H])==χ*adjoint(χ)
 f=EigenFamily(H,:general;observables=[operator(:A,H)],eigenvalues=[n->n])
 @test !isequal(overlap(ket(f,1),ket(f,2)),0)
end
