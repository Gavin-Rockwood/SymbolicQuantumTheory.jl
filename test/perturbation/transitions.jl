@testset "resonant retained exchange and partial SW" begin
    @variables ω Ω g λ
    h=ContinuousSpace(:retained_mode);s=HilbertSpace(:retained_spin;algebra=pauli_algebra())
    o=operators(h);σ=operators(s);full=(h,s)
    embed(a)=normalform(a;space=full)
    eq(a,b)=normalform(a-b;space=full).op===:zero
    sp=(σ.sx+im*σ.sy)/2;R=o.a*sp;C=o.adag*sp
    H0=embed(ω*o.n)+embed((Ω/2)*σ.sz)
    H=H0+λ*g*(o.a+o.adag)*σ.sx
    blocks=transition_blocks(full;occupations=(o.n,),spins=(σ.sz,),retain=tr->sum(tr.occupation_changes)+sum(tr.spin_changes)==0)
    solver=TransitionSolver(;occupations=(o.n,),spins=(σ.sz,))
    @test eq(retainedpart(H,blocks),H0+λ*g*(R+R'))
    @test eq(eliminatedpart(H,blocks),λ*g*(C+C'))
    @test eq(retainedpart(retainedpart(H,blocks),blocks),retainedpart(H,blocks))
    @test eq(retainedpart(H,blocks)+eliminatedpart(H,blocks),H)
    r=schrieffer_wolff(H;parameter=λ,order=2,decomposition=blocks,solver)
    expected=H0+λ*g*(R+R')+λ^2*g^2/(Ω+ω)*(o.n*σ.sz+embed(σ.sz)/2-identityoperator(full)/2)
    @test eq(r.effective_hamiltonian,expected)
    @test eq(r.generator_coefficients[1],g/(Ω+ω)*(C-C'))
    @test eq(r.generator_coefficients[2],g^2/(2ω*(Ω+ω))*(o.adag^2-o.a^2)*σ.sz)
    @test r.residual.op===:zero
    @test eq(transform(o.a+o.adag,r;order=1),embed(o.a+o.adag)-λ*g/(Ω+ω)*embed(σ.sx))
    @test eq(transform(σ.sx,r;order=1),embed(σ.sx)+λ*g/(Ω+ω)*(o.a+o.adag)*σ.sz)
    @test all(d->d isa TransitionDenominator,r.denominators)
    # Degenerate exchange is retained, not divided by Ω-ω.
    resonant=schrieffer_wolff(substitute(H,Dict(Ω=>ω));parameter=λ,order=2,decomposition=blocks,solver)
    @test eq(resonant.effective_hamiltonian,substitute(expected,Dict(Ω=>ω)))
    @test resonant.residual.op===:zero
    diagonal=transition_blocks(full;occupations=(o.n,),spins=(σ.sz,),retain=tr->all(iszero,tr.occupation_changes)&&all(iszero,tr.spin_changes))
    @test_throws ArgumentError schrieffer_wolff(substitute(H,Dict(Ω=>ω));parameter=λ,order=1,decomposition=diagonal,solver)
    complete=schrieffer_wolff(H;parameter=λ,order=2,decomposition=diagonal,solver)
    rotating_shift=g^2/(Ω-ω)*(o.n*σ.sz+embed(σ.sz)/2+identityoperator(full)/2)
    counter_shift=g^2/(Ω+ω)*(o.n*σ.sz+embed(σ.sz)/2-identityoperator(full)/2)
    @test eq(complete.effective_hamiltonian,H0+λ^2*(rotating_shift+counter_shift))
    asymmetric=transition_blocks(full;occupations=(o.n,),spins=(σ.sz,),retain=tr->sum(tr.spin_changes)>=0)
    @test_throws ArgumentError retainedpart(H,asymmetric)
    nonboolean=transition_blocks(full;occupations=(o.n,),spins=(σ.sz,),retain=tr->1)
    @test_throws ArgumentError retainedpart(H,nonboolean)
    empty=transition_blocks(full;occupations=(o.n,),spins=(σ.sz,),retain=tr->false)
    @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,order=1,decomposition=empty,solver)
    @test_throws ArgumentError TransitionSolver(;spins=(σ.sx,))
    @test_throws ArgumentError TransitionSolver(;spins=(σ.sz,σ.sz))
    @test_throws ArgumentError TransitionSolver(;occupations=(o.n,),levels=(0,1))
    # Nonlinear number-dependent spin splitting exercises the mixed gap solver.
    @variables K
    nonlinear=H0+K*o.n*σ.sz
    first=schrieffer_wolff(nonlinear+λ*g*(C+C');parameter=λ,order=1,decomposition=blocks,solver)
    expected_s=g*(C*occupation_function(o.n,n->1/(Ω+ω+K*(2n+1)))+
                  C'*occupation_function(o.n,n->1/(-Ω-ω+K*(1-2n))))
    @test eq(first.generator,λ*expected_s)
    # Independent finite matrix comparison: only low oscillator occupations.
    N=9;one=Matrix{ComplexF64}(LinearAlgebra.I,N,N);eye=kron(one,ComplexF64[1 0;0 1])
    a=zeros(ComplexF64,N,N)
    for j in 1:N-1;a[j,j+1]=sqrt(j);end
    matrices=Dict(o.a=>kron(a,ComplexF64[1 0;0 1]),o.adag=>kron(a',ComplexF64[1 0;0 1]),o.n=>kron(a'*a,ComplexF64[1 0;0 1]),
        σ.sx=>kron(one,ComplexF64[0 1;1 0]),σ.sy=>kron(one,ComplexF64[0 -im;im 0]),σ.sz=>kron(one,ComplexF64[1 0;0 -1]))
    function scalar(c,p;level=nothing)
        replacements=Dict{Any,Any}(λ=>p,ω=>1.4,Ω=>1.4,g=>0.3)
        level===nothing || (replacements[SQT.OCCUPATION_COORDINATE]=level)
        ComplexF64(Symbolics.value(Symbolics.substitute(c,replacements;fold=Val(true))))
    end
    function mv(x,p)
        x isa QExpr || return scalar(x,p)
        haskey(matrices,x) && return matrices[x]
        x.op===:identity && return eye
        x.op===:zero && return zero(eye)
        x.op===:occupation && return kron(Matrix(LinearAlgebra.Diagonal([scalar(x.args[2],p;level=n) for n in 0:N-1])),ComplexF64[1 0;0 1])
        x.op===:scale && return mv(x.args[1],p)*mv(x.args[2],p)
        x.op===:add && return sum(mv(v,p) for v in x.args)
        x.op===:mul && return mv(x.args[1],p)*mv(x.args[2],p)
        x.op===:power && return mv(x.args[1],p)^x.args[2]
        error("unsupported matrix node")
    end
    errors=Float64[]
    for p in (0.08,0.04)
        U=exp(mv(resonant.generator,p));exact=U*mv(H,p)*U'
        @test isapprox(U*U',eye;atol=1e-13)
        push!(errors,maximum(abs,(exact-mv(resonant.effective_hamiltonian,p))[1:8,1:8]))
        @test errors[end]<0.2p^3
        drive=transform(o.a+o.adag,resonant;order=1)
        @test maximum(abs,(U*mv(embed(o.a+o.adag),p)*U'-mv(drive,p))[1:8,1:8])<0.2p^2
    end
    @test 7.5<errors[1]/errors[2]<8.5
end

@testset "retained harmonic resonance" begin
    @variables Ω ν g λ t
    h=HilbertSpace(:retained_driven_spin;algebra=pauli_algebra());s=operators(h)
    sp=(s.sx+im*s.sy)/2
    blocks=transition_blocks(h;spins=(s.sz,),time=t,retain=tr->isequal(tr.frequency,-sum(tr.spin_changes)*ν))
    solver=HarmonicSolver(TransitionSolver(;spins=(s.sz,)))
    H0=(Ω/2)*s.sz;H=H0+λ*g*cos(ν*t)*s.sx
    near=(g/2)*(exp(-im*ν*t)*sp+exp(im*ν*t)*sp')
    eq(a,b)=SQT.time_clean(a-b,t,(h,)).op===:zero
    @test eq(retainedpart(H,blocks),H0+λ*near)
    r=schrieffer_wolff(H;parameter=λ,time=t,order=2,decomposition=blocks,solver)
    @test eq(r.effective_hamiltonian,H0+λ*near+λ^2*g^2/(4*(Ω+ν))*s.sz)
    @test r.residual.op===:zero
    @test eq(r.generator_coefficients[1],g/(2*(Ω+ν))*(exp(im*ν*t)*sp-exp(-im*ν*t)*sp'))
    resonant=schrieffer_wolff(substitute(H,Dict(Ω=>ν));parameter=λ,time=t,order=2,decomposition=blocks,solver)
    @test eq(resonant.effective_hamiltonian,(ν/2)*s.sz+λ*near+λ^2*g^2/(8ν)*s.sz)
    @test resonant.residual.op===:zero
    @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,order=1,decomposition=blocks,solver)
    all_off=transition_blocks(h;spins=(s.sz,),time=t,retain=tr->all(iszero,tr.spin_changes)&&isequal(tr.frequency,0))
    @test_throws ArgumentError schrieffer_wolff(substitute(H,Dict(Ω=>ν));parameter=λ,time=t,order=1,decomposition=all_off,solver)
    @test any(d->all(iszero,d.transition.spin_changes) && !isequal(d.transition.frequency,0),r.denominators)
end

@testset "coupler elimination retains qubit exchange" begin
    @variables ω1 ω2 ωc g1 g2 J λ
    spaces=(ContinuousSpace(:q1),ContinuousSpace(:q2),ContinuousSpace(:coupler))
    a,b,c=map(operators,spaces);ns=(a.n,b.n,c.n)
    F(f)=occupation_function(ns,f)
    H0=F((x,y,z)->ω1*x+ω2*y+ωc*z)
    embed(x)=normalform(x;space=spaces)
    T1=embed(a.adag*c.a);T2=embed(b.adag*c.a);T12=embed(a.adag*b.a)
    V=g1*(T1+T1')+g2*(T2+T2')+J*(T12+T12')
    blocks=transition_blocks(spaces;occupations=ns,retain=tr->tr.occupation_changes[3]==0)
    solver=TransitionSolver(;occupations=ns)
    r=schrieffer_wolff(H0+λ*V;parameter=λ,order=2,decomposition=blocks,solver)
    shift=F((x,y,z)->g1^2/(ω1-ωc)*(x-z)+g2^2/(ω2-ωc)*(y-z))
    mediated=(g1*g2/2)*(1/(ω1-ωc)+1/(ω2-ωc))
    expected=H0+λ*J*(T12+T12')+λ^2*(shift+mediated*(T12+T12'))
    @test normalform(r.effective_hamiltonian-expected).op===:zero
    @test r.residual.op===:zero
    @test normalform(retainedpart(r.effective_hamiltonian,blocks)-r.effective_hamiltonian).op===:zero
    degenerate=schrieffer_wolff(substitute(H0+λ*V,Dict(ω2=>ω1));parameter=λ,order=2,decomposition=blocks,solver)
    @test normalform(degenerate.effective_hamiltonian-substitute(expected,Dict(ω2=>ω1))).op===:zero
end
