import LinearAlgebra
@testset "occupation-dependent SW and matrix checks" begin
    @variables ω K g λ
    h=ContinuousSpace(:kerr_sw); o=operators(h)
    F(f)=occupation_function(o.n,f)
    eq(a,b)=normalform(a-b).op===:zero
    H0=ω*o.n+(K/2)*o.n*(o.n-1)
    blocks=BlockDecomposition(h,A->occupation_diagonal(A,o.n))
    solver=OccupationSolver(o.n;levels=0:6)
    H=H0+λ*g*(o.a+o.adag)
    r=schrieffer_wolff(H;parameter=λ,order=2,decomposition=blocks,solver)
    d(n)=ω+K*n
    s1=g*(o.adag*F(n->1/d(n))-o.a*F(n->1/d(n-1)))
    s2=(K*g^2/2)*(o.a^2*F(n->1/(d(n-2)*d(n-1)*(d(n-2)+d(n-1))))-
                     o.adag^2*F(n->1/(d(n)*d(n+1)*(d(n)+d(n+1)))))
    shift=g^2*F(n->n/d(n-1)-(n+1)/d(n))
    @test eq(r.generator,λ*s1+λ^2*s2)
    @test eq(r.effective_hamiltonian,H0+λ^2*shift)
    @test eq(r.generator+r.generator',zerooperator(h))
    @test r.residual.op===:zero
    @test length(r.denominators)==4
    @test all(c->c isa OccupationDenominator && c.levels==Tuple(0:6),r.denominators)
    drive=transform(o.a+o.adag,r;order=1)
    correction=2g*F(n->n/d(n-1)-(n+1)/d(n))+
        g*o.adag^2*F(n->1/d(n+1)-1/d(n))+
        g*o.a^2*F(n->1/d(n-1)-1/d(n-2))
    @test eq(drive,o.a+o.adag+λ*correction)
    @test eq(substitute(r.effective_hamiltonian,Dict(K=>0)),ω*o.n-λ^2*g^2/ω*identityoperator(h))
    @test eq(substitute(r.generator,Dict(K=>0)),λ*g/ω*(o.adag-o.a))
    # The independent oracle evaluates f(n) on a finite number basis. Compare only
    # low occupations: the symbolic algebra never asserts the cutoff commutator.
    N=14
    a=zeros(ComplexF64,N,N)
    for j in 1:N-1; a[j,j+1]=sqrt(j); end
    eye=Matrix{ComplexF64}(LinearAlgebra.I,N,N)
    matrices=Dict(o.a=>a,o.adag=>a',o.n=>Matrix(LinearAlgebra.Diagonal(ComplexF64.(0:N-1))))
    function scalar_value(c,t;level=nothing)
        replacements=Dict(ω=>1.7,K=>0.23,g=>0.4,λ=>t)
        level===nothing || (replacements[SQT.OCCUPATION_COORDINATE]=level)
        ComplexF64(Symbolics.value(Symbolics.substitute(c,replacements;fold=Val(true))))
    end
    function mv(x,t)
        x isa QExpr || return scalar_value(x,t)
        haskey(matrices,x) && return matrices[x]
        x.op===:occupation && return Matrix(LinearAlgebra.Diagonal([scalar_value(x.args[2],t;level=n) for n in 0:N-1]))
        x.op===:identity && return eye
        x.op===:zero && return zero(eye)
        x.op===:scale && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:add && return sum(mv(v,t) for v in x.args)
        x.op===:mul && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:power && return mv(x.args[1],t)^x.args[2]
        error("unsupported oracle node $(x.op)")
    end
    errors=Float64[]
    for t in (0.08,0.04)
        U=exp(mv(r.generator,t)); exact=U*mv(H,t)*U'
        @test isapprox(U*U',eye;atol=2e-14)
        push!(errors,maximum(abs,(exact-mv(r.effective_hamiltonian,t))[1:5,1:5]))
        @test errors[end]<0.1t^3
        @test maximum(abs,(U*mv(o.a+o.adag,t)*U'-mv(drive,t))[1:5,1:5])<0.5t^2
        spectrum=LinearAlgebra.eigvals(LinearAlgebra.Hermitian(mv(H,t)))
        @test maximum(abs,spectrum[1:5]-real.(LinearAlgebra.diag(mv(r.effective_hamiltonian,t)))[1:5])<0.1t^4
    end
    @test 7.5<errors[1]/errors[2]<8.5
end

@testset "occupation resonances and solver contracts" begin
    h=ContinuousSpace(:resonance); o=operators(h)
    blocks=BlockDecomposition(h,A->occupation_diagonal(A,o.n))
    @variables λ
    @test_throws ArgumentError OccupationSolver(o.n;levels=(-1,))
    @test_throws ArgumentError OccupationSolver(o.a)
    @test_throws ArgumentError solve_generator(OccupationSolver(o.n),o.n,o.n,blocks)
    @test_throws ArgumentError solve_generator(OccupationSolver(o.n),o.a,o.adag,blocks)
    @test_throws ArgumentError schrieffer_wolff(λ*(o.a+o.adag);parameter=λ,order=1,decomposition=blocks,solver=OccupationSolver(o.n))
    # E(n+1)-E(n)=n-2: resonance at n=2 without imposing a cutoff.
    E=occupation_function(o.n,n->n*(n-1)/2-2n)
    @test_throws ArgumentError solve_generator(OccupationSolver(o.n),E,o.a+o.adag,blocks)
    # A nonlinear gap with a known sampled resonance.
    cubic=occupation_function(o.n,n->(n-2)^3-(n-2))
    @test_throws ArgumentError solve_generator(OccupationSolver(o.n;levels=0:4),cubic,o.adag,blocks)
    # Do not sample an unphysical source n=0 for a lowering transition. E(-1)
    # is singular here, but every required source and target has finite energy.
    rational=occupation_function(o.n,n->1/(n+1))
    rational_solution=solve_generator(OccupationSolver(o.n),rational,o.a,blocks)
    @test normalform(commutator(rational,rational_solution.generator)-o.a).op===:zero
    # The lowering gap vanishes only at n=0, where a annihilates the vacuum.
    safe=occupation_function(o.n,n->n*(n+1)/2)
    sol=solve_generator(OccupationSolver(o.n),safe,o.a,blocks)
    @test length(sol.denominators)==1
    @test sol.denominators[1].shift == -1
    @test normalform(commutator(safe,sol.generator)-o.a).op===:zero
end
