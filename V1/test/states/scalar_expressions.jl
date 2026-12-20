@testset "scalar quantum contractions and collapse" begin
    H=HilbertSpace(:scalar_scope;dimension=2); K=HilbertSpace(:other_scope)
    ψ,φ=ket(:ψ,H),ket(:φ,H); u,v=ket(:u,H;normalized=false),ket(:v,H;normalized=false)
    A=operator(:A,H); s=ψ'*φ; t=φ'*ψ
    @test s isa QExpr && isscalar(s) && signature(s)==Signature()
    @test (ψ'*ψ).op===:overlap
    @test tr(ψ*ψ').op===:trace && isscalar(tr(ψ*ψ'))
    @test adjoint(s)==t && conj(s)==t
    @test s*A==A*s && s*(t*A)==(s*t)*A
    @test s*t==t*s
    @test (s*t)*s == s*(s*t) == s^2*t
    @test signature(s*φ')==signature(φ')
    @test signature(s*φ)==signature(φ)
    @test signature(s*A)==signature(A)
    @test simplify((u+v)'*(u+v))==u'*u+u'*v+v'*u+v'*v
    @test simplify((ψ+φ)'*(ψ+φ))==2IDENTITY+s+t
    @test repr(simplify((ψ+φ)'*(ψ+φ))) in ("2 + ⟨ψ|φ⟩ + ⟨φ|ψ⟩","2 + ⟨φ|ψ⟩ + ⟨ψ|φ⟩")
    @test repr(simplify(ψ'*ψ))=="1"
    @test repr(2identityoperator(H))=="2 𝕀"
    @test simplify((im*ψ+φ)'*(ψ+2φ))==(-im+2)*IDENTITY-2im*s+t
    @test simplify((ψ+φ)'*v)==ψ'*v+φ'*v
    @test simplify(u'*(ψ+φ))==u'*ψ+u'*φ
    @test simplify(simplify((ψ+φ)'*(ψ+φ)))==simplify((ψ+φ)'*(ψ+φ))
    @test simplify((A+A')^2)==(A+A')^2
    @test_throws ArgumentError simplify((ψ+φ)'*(ψ+φ);max_steps=5)
    @test_throws ArgumentError collapse_scalars((ψ+φ)'*(ψ+φ);max_steps=5)
    @test_throws ArgumentError overlap(ψ,ket(:other,K))

    native=collapse_scalars(s;reduce=false)
    @test native isa Complex{Num} && isequal(native,collapse_scalars(native))
    @test TermInterface.operation(Symbolics.unwrap(native))===SymbolicQuantumTheory.qoverlap
    @test Tuple(SymbolicQuantumTheory.display_operand.(TermInterface.arguments(Symbolics.unwrap(native))))==(ψ,φ)
    @test collapse_scalars(ψ'*ψ)==1 && collapse_scalars(tr(ψ*ψ'))==1
    @test collapse_scalars(ψ'*ψ;reduce=false) isa Complex{Num}
    @test isequal(collapse_scalars(tr(A);reduce=false),collapse_scalars(tr(A)))
    @test collapse_scalars(s*A)==native*A
    @test collapse_scalars((ψ'*ψ)*A)==A
    @test repr(QuantumDisplay(collapse_scalars((ψ+φ)'*(ψ+φ)))) in ("2 + 𝕆(ψ | φ) + 𝕆(φ | ψ)","2 + 𝕆(φ | ψ) + 𝕆(ψ | φ)")
    @test occursin("real",repr(QuantumDisplay(real(native))))
    @test occursin("imag",repr(QuantumDisplay(imag(native))))
    p1,p2=ket(:same,H),ket(:same,H)
    @test !isequal(collapse_scalars(p1'*ψ;reduce=false),collapse_scalars(p2'*ψ;reduce=false))
    @variables q
    osc=ContinuousSpace(:qualifier_display)
    qx,qp=position_state(osc,q),momentum_state(osc,q)
    labelled=collapse_scalars(qx'*qp;reduce=false)
    @test repr(QuantumDisplay(labelled;explicit=true))=="𝕆(q_x | q_p)"
    @test !isequal(labelled,collapse_scalars(qp'*qx;reduce=false))

    custom=EigenFamily(H,:symbolic_state;overlap_hook=(a,b)->s,expectation_hook=(a,k)->s)
    k=ket(custom,1)
    @test simplify(k'*k)==s
    @test expectation(A,k)==s
    invalid=EigenFamily(H,:invalid_overlap;overlap_hook=(a,b)->A)
    @test_throws ArgumentError simplify(ket(invalid,1)'*ket(invalid,2))
end

@testset "scoped completeness and indexed contractions" begin
    H=HilbertSpace(:complete_labels;dimension=2)
    f=EigenFamily(H,:basis;orthogonal=true)
    m=CountingMeasure(1:2); i=Index(:i,m); ki=ket(f,indexvalue(i))
    x,y=ket(:x,H),ket(:y,H)
    b=bound_sum(i,(ki'*x)*y')
    @test isbra(b) && signature(b)==signature(y')
    expected=foldl(+,( (ket(f,j)'*x)*y' for j in m.values ))
    @test expand_finite(b)==expected
    @test signature(collapse_scalars(expand_finite(b)))==signature(y')
    @test isequal(expand_finite(collapse_scalars(bound_sum(i,ki'*x);reduce=false)),
                  collapse_scalars(expand_finite(bound_sum(i,ki'*x));reduce=false))
    @test isequal(substitute(collapse_scalars(ki'*x;reduce=false),Dict(indexvalue(i)=>2)),collapse_scalars(ket(f,2)'*x;reduce=false))
    @test substitute(b,Dict(indexvalue(i)=>2))==b
    plain=bound_sum(i,ki*ki')
    @test simplify(plain)==plain
    declaration=complete_basis(f,m)
    resolved=bound_sum(i,ki*ki';complete=declaration)
    @test simplify(resolved)==identityoperator(H)
    @test simplify(resolved*x)==x
    @test simplify(y'*resolved*x)==y'*x
    @test collapse_scalars(resolved)==identityoperator(H)
    @test collapse_scalars(resolved;reduce=false)==resolved
    @test_throws ArgumentError complete_basis(f,CountingMeasure((1,)))
    @test_throws ArgumentError bound_sum(i,(ki'*x)*y';complete=declaration)
    j=Index(:j,CountingMeasure(2:3))
    @test_throws ArgumentError bound_sum(j,ket(f,indexvalue(j))*ket(f,indexvalue(j))';complete=declaration)
    c=ContinuousSpace(:continuous_resolution)
    qf=eigenfamily(c,:position); dx=normalization_convention(qf).measure
    z=Index(:x,dx); kx=ket(qf,indexvalue(z))
    @test simplify(bound_integral(z,kx*kx';complete=complete_basis(qf,dx)))==identityoperator(c)
end

@testset "typed scalar units and scalar series" begin
    m=finite_hilbert_model(:scalar_model,2)
    ψ=ket(:ψ,m;amplitudes=(1,0)); A=identitymap(m.object)
    v=ψ'*ψ
    @test isscalar(v) && !isscalar(A)
    @test domain(v)==codomain(v)==tensorunit(mapcontext(m))
    @test collapse_scalars(overlap(ψ,ψ;model=m))==1
    @test collapse_scalars(tr(A;model=m))==2
    c=tr(A;model=m)
    @test collapse_scalars(tensor(c,A))==2A
    @test collapse_scalars(tensor(A,c))==2A
    @test collapse_scalars(ψ*c)==2ψ
    @test collapse_scalars(c*ψ')==2ψ'
    @test !isequal(collapse_scalars(v),0) # unresolved contextual scalar until realization
    legacy_space=HilbertSpace(:separate)
    legacy=ket(:p,legacy_space)'*ket(:q,legacy_space)
    @test_throws ArgumentError legacy*v
    @test_throws ArgumentError v*legacy
    other=finite_hilbert_model(:other_context,2)
    @test_throws ArgumentError tensor(c,identitymap(other.object))

    @variables t
    H=HilbertSpace(:scalar_series); p=ket(:p,H); q=ket(:q,H)
    F=(p+t*q)'*(p+t*q)
    series=power_series(F;parameter=t,order=1)
    expected=1+t*collapse_scalars(p'*q+q'*p)
    @test isequal(Symbolics.simplify(collapse_scalars(series)-expected),0)
    @test isequal(Symbolics.simplify(collapse_scalars(differentiate(F,t))-(expected-1)/t-2t),0)
    A2=operator(:A,H)
    @test isequal(Symbolics.simplify(collapse_scalars(differentiate(tr(t*A2),t))-collapse_scalars(tr(A2))),0)
end
