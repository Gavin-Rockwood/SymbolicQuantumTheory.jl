@testset "coupled nonlinear modes and matrix oracle" begin
    @variables λ g Δ K
    h1=ContinuousSpace(:coupled_one);h2=ContinuousSpace(:coupled_two)
    a=operators(h1);b=operators(h2);ns=(a.n,b.n);full=(h1,h2)
    F(f)=occupation_function(ns,f)
    blocks=BlockDecomposition(full,A->occupation_diagonal(A,ns))
    eq(x,y)=normalform(x-y;space=full).op===:zero
    T=a.adag*b.a
    # Symbolic multivariate energy denominators, with exact symbolic validation.
    E=F((x,y)->Δ*x+(K/2)*(x*(x-1)+y*(y-1)))
    first=schrieffer_wolff(E+λ*g*(T+T');parameter=λ,order=1,decomposition=blocks,solver=OccupationSolver(ns))
    expected=T*F((x,y)->g/(Δ+K*(x-y+1))) + T'*F((x,y)->g/(-Δ+K*(-x+y+1)))
    @test eq(first.generator,λ*expected)
    @test first.residual.op===:zero
    # Exact rational nonlinear coefficients keep the second-order example small,
    # without imposing a numerical Fock truncation on the symbolic calculation.
    energy(x,y)=5x+2y+(1//10)*x*(x-1)+(1//7)*x*y
    H0=F(energy); H=H0+λ*g*(T+T')
    r=schrieffer_wolff(H;parameter=λ,order=2,decomposition=blocks,solver=OccupationSolver(ns;levels=((0,1),(1,0),(1,1))))
    plus(x,y)=energy(x+1,y-1)-energy(x,y)
    minus(x,y)=energy(x-1,y+1)-energy(x,y)
    shift=F((x,y)->-g^2*((x+1)*y/plus(x,y)+x*(y+1)/minus(x,y)))
    @test eq(r.effective_hamiltonian,H0+λ^2*shift)
    @test r.residual.op===:zero
    @test eq(r.generator+r.generator',zerooperator(full))
    drive=transform(a.a+a.adag,r;order=1)
    @test signature(drive)==signature(H0)
    @test all(c->c.shift isa Tuple && length(c.shift)==2,r.denominators)
    @test_throws ArgumentError OccupationSolver(ns;levels=(0,1))
    @test_throws ArgumentError OccupationSolver(ns;levels=((0,-1),))
    degenerate=F((x,y)->x+y)
    @test_throws ArgumentError solve_generator(OccupationSolver(ns),degenerate,T+T',blocks)
    # A sampled resonance lying away from the minimum corner and coordinate rays.
    resonant=F((x,y)->(x-y)^4)
    @test_throws ArgumentError solve_generator(OccupationSolver(ns;levels=((0,1),)),resonant,T,blocks)
    N=7; one=Matrix{ComplexF64}(LinearAlgebra.I,N,N)
    ladder=zeros(ComplexF64,N,N)
    for j in 1:N-1;ladder[j,j+1]=sqrt(j);end
    eye=kron(one,one)
    am=kron(ladder,one);bm=kron(one,ladder)
    matrices=Dict(a.a=>am,a.adag=>am',a.n=>am'*am,b.a=>bm,b.adag=>bm',b.n=>bm'*bm)
    function scalar(c,t,extra=Dict())
        replacements=Dict{Any,Any}(λ=>t,g=>0.4);merge!(replacements,extra)
        ComplexF64(Symbolics.value(Symbolics.substitute(c,replacements;fold=Val(true))))
    end
    function mv(x,t)
        x isa QExpr || return scalar(x,t)
        haskey(matrices,x) && return matrices[x]
        x.op===:identity && return eye
        x.op===:zero && return zero(eye)
        if x.op===:occupation
            numbers=SQT.occupation_tuple(x.args[1]);cs=SQT.occupation_coordinates(numbers)
            vals=ComplexF64[]
            for i in 0:N-1,j in 0:N-1
                replacements=Dict(cs[k]=>(numbers[k]==a.n ? i : j) for k in eachindex(numbers))
                push!(vals,scalar(x.args[2],t,replacements))
            end
            return Matrix(LinearAlgebra.Diagonal(vals))
        end
        x.op===:scale && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:add && return sum(mv(v,t) for v in x.args)
        x.op===:mul && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:power && return mv(x.args[1],t)^x.args[2]
        error("unsupported matrix node")
    end
    low=[i*N+j+1 for i in 0:2 for j in 0:2]; errors=Float64[]
    for t in (0.08,0.04)
        U=exp(mv(r.generator,t));exact=U*mv(H,t)*U'
        @test isapprox(U*U',eye;atol=1e-13)
        push!(errors,maximum(abs,(exact-mv(r.effective_hamiltonian,t))[low,low]))
        @test errors[end]<0.2t^3
        @test maximum(abs,(U*(am+am')*U'-mv(drive,t))[low,low])<0.2t^2
    end
    @test 7.5<errors[1]/errors[2]<8.5
end
