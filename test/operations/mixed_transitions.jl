@testset "mixed Pauli and occupation-function algebra" begin
    @variables ω K
    h=ContinuousSpace(:mixed_mode);s=HilbertSpace(:mixed_spin;algebra=pauli_algebra())
    o=operators(h);σ=operators(s);full=(h,s)
    F(f)=occupation_function(o.n,f)
    eq(a,b)=normalform(normalform(a;space=full)-normalform(b;space=full);space=full).op===:zero
    f=F(n->1/(ω+K*n));sp=(σ.sx+im*σ.sy)/2
    @test eq(f*σ.sx,σ.sx*f)
    @test eq((o.a*f)*σ.sx,F(n->1/(ω+K*(n+1)))*o.a*σ.sx)
    @test eq(σ.sx*f*σ.sy,im*σ.sz*f)
    @test eq((o.a*sp*f)',f'*o.adag*sp')
    @test eq(sp*f*sp',((identityoperator(s)+σ.sz)/2)*f)
    @test eq(sp*f*sp,zerooperator(full))
    @test eq(σ.sx*f*σ.sx,f)
    @test signature(normalform(σ.sz*f))==signature(identityoperator(full))
    @test !occursin("occupation",repr(MIME"text/latex"(),normalform(σ.sz*f)))
    h2=ContinuousSpace(:mixed_mode_two);b=operators(h2)
    f2=occupation_function((o.n,b.n),(x,y)->1/(ω+K*x*y))
    @test normalform(σ.sx*f2*σ.sy-im*σ.sz*f2).op===:zero
    second=HilbertSpace(:mixed_second_spin;algebra=pauli_algebra());τ=operators(second)
    @test normalform((σ.sx*τ.sx)*f*(σ.sy*τ.sy)+σ.sz*τ.sz*f).op===:zero
    @test normalform(σ.sx*f*τ.sy-τ.sy*f*σ.sx).op===:zero
    @test normalform((sp*((τ.sx+im*τ.sy)/2))*f*(sp*((τ.sx+im*τ.sy)/2))).op===:zero
    @test_throws ArgumentError normalform(operator(:unknown,s)*f)
    ctx=SQT.transition_context((o.n,),(σ.sz,);max_terms=1)
    @test_throws ArgumentError SQT.transition_terms(σ.sx,ctx)
end
