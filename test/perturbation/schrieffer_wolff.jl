@testset "SW blocks and generator solvers" begin
    @variables λ Δ g
    h=HilbertSpace(:sw_blocks;algebra=pauli_algebra())
    s=operators(h); I=identityoperator(h)
    P=(I+s.sz)/2; Q=(I-s.sz)/2
    d=BlockDecomposition((P,Q))
    eq(a,b)=SQT.sw_zero(a-b,(h,))
    @test eq(diagonalpart(s.sx+s.sz,d),s.sz)
    @test eq(offdiagonalpart(s.sx+s.sz,d),s.sx)
    @test_throws ArgumentError BlockDecomposition(())
    @test_throws ArgumentError BlockDecomposition((P,))
    @test_throws ArgumentError BlockDecomposition((P,P,Q))
    @test_throws ArgumentError BlockDecomposition((s.sx,I-s.sx))
    sp=(s.sx+im*s.sy)/2; sm=sp'
    solver=EigenoperatorSolver((sp=>Δ,sm=>-Δ))
    H0=(Δ/2)*s.sz; V=g*s.sx
    sol=solve_generator(solver,H0,V,d)
    @test eq(sol.generator,im*g/Δ*s.sy)
    @test length(sol.denominators)==2
    @test eq(solve_generator(EigenoperatorSolver((sp=>Δ,sp=>Δ,sm=>-Δ)),H0,V,d).generator,sol.generator)
    @test_throws ArgumentError solve_generator(EigenoperatorSolver(),H0,V,d)
    @test_throws ArgumentError solve_generator(EigenoperatorSolver((sp=>Δ,)),H0,V,d)
    @test_throws ArgumentError solve_generator(EigenoperatorSolver((sp=>2Δ,sm=>-Δ)),H0,V,d)
    @test_throws ArgumentError solve_generator(EigenoperatorSolver((s.sx=>0,)),zerooperator(h),V,d)
    H=H0+λ*V
    for bad in ((h0,r,d)->r, (h0,r,d)->-im*g/Δ*s.sy,
                (h0,r,d)->im*g/Δ*s.sy+im*s.sz,
                (h0,r,d)->λ*im*g/Δ*s.sy)
        @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,order=1,decomposition=d,solver=bad)
    end
    custom=(h0,r,d)->GeneratorSolution(im*g/Δ*s.sy;denominators=(Δ,))
    @test eq(schrieffer_wolff(H;parameter=λ,order=1,decomposition=d,solver=custom).generator,λ*sol.generator)
    @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,order=1,decomposition=BlockDecomposition(h,A->2A),solver)
    @test_throws ArgumentError schrieffer_wolff(H0+im*λ*V;parameter=λ,order=1,decomposition=d,solver)
    @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,order=-1,decomposition=d,solver)
    @test_throws ArgumentError schrieffer_wolff(s.sx+λ*s.sz;parameter=λ,order=1,decomposition=d,solver)
    @test schrieffer_wolff(H0+λ*s.sz;parameter=λ,order=2,decomposition=d).generator.op===:zero
    @test eq(schrieffer_wolff(H;parameter=λ,order=0,decomposition=d).effective_hamiltonian,H0)
    ospace=ContinuousSpace(:sw_inferred); o=operators(ospace)
    # A zero diagonal map is enough to specify the eliminated sector to the solver.
    off=BlockDecomposition(ospace,A->zerooperator(ospace))
    inferred=solve_generator(EigenoperatorSolver(),Δ*o.n,o.a+o.adag,off)
    @test SQT.sw_zero(inferred.generator-(-o.a+o.adag)/Δ,(ospace,))
end

@testset "SW two-level fourth order and matrix oracle" begin
    @variables λ Δ g
    h=HilbertSpace(:sw_spin;algebra=pauli_algebra()); s=operators(h)
    I=identityoperator(h); d=BlockDecomposition(((I+s.sz)/2,(I-s.sz)/2))
    sp=(s.sx+im*s.sy)/2
    solver=EigenoperatorSolver((sp=>Δ,sp'=>-Δ))
    H=(Δ/2)*s.sz+λ*g*s.sx
    r=schrieffer_wolff(H;parameter=λ,order=4,decomposition=d,solver)
    eq(a,b)=SQT.sw_zero(a-b,(h,))
    @test eq(r.generator,im*(λ*g/Δ-(4//3)*λ^3*g^3/Δ^3)*s.sy)
    @test eq(r.effective_hamiltonian,(Δ/2+λ^2*g^2/Δ-λ^4*g^4/Δ^3)*s.sz)
    @test eq(r.transformed_hamiltonian,r.effective_hamiltonian)
    @test r.residual.op===:zero
    @test length(r.generator_coefficients)==4
    @test r.generator_coefficients[2].op===:zero
    @test r.generator_coefficients[4].op===:zero
    @test eq(transform(s.sx,r;order=2),(1-2λ^2*g^2/Δ^2)*s.sx+2λ*g/Δ*s.sz)
    @test eq(transform(λ*s.sx,r;order=2),λ*s.sx+2λ^2*g/Δ*s.sz)
    @test eq(transform(s.sx,r;order=0),s.sx)
    @test_throws ArgumentError transform(s.sx,r;order=5)
    @test_throws ArgumentError transform(s.sx,r;order=true)
    matrices=Dict(s.sx=>ComplexF64[0 1;1 0],s.sy=>ComplexF64[0 -im;im 0],s.sz=>ComplexF64[1 0;0 -1])
    eye=ComplexF64[1 0;0 1]
    function mv(x,t)
        x isa QExpr || return ComplexF64(Symbolics.value(Symbolics.substitute(x,Dict(λ=>t,Δ=>2.0,g=>0.7);fold=Val(true))))
        haskey(matrices,x) && return matrices[x]
        x.op===:identity && return eye
        x.op===:zero && return zero(eye)
        x.op===:scale && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:add && return sum(mv(v,t) for v in x.args)
        x.op===:mul && return mv(x.args[1],t)*mv(x.args[2],t)
        x.op===:power && return mv(x.args[1],t)^x.args[2]
        error("unhandled matrix node $(x.op)")
    end
    errors=Float64[]
    for t in (0.1,0.05)
        U=exp(mv(r.generator,t)); exact=U*mv(H,t)*U'
        @test isapprox(U*U',eye;atol=1e-14)
        @test maximum(abs,exact-mv(r.effective_hamiltonian,t))<0.04*t^5
        @test abs(real(mv(r.effective_hamiltonian,t)[1,1])-sqrt(1+(0.7t)^2))<0.01*t^6
        @test isapprox(abs(exact[1,2])/t^5, (16/5)*0.7^5/2^4; rtol=0.005)
        push!(errors,abs(exact[1,2]))
    end
    @test 31<errors[1]/errors[2]<33
end

@testset "SW dispersive oscillator and ambient blocks" begin
    @variables λ Ω ω g
    h=HilbertSpace(:sw_qubit;algebra=pauli_algebra()); s=operators(h)
    k=ContinuousSpace(:sw_oscillator); o=operators(k); full=(h,k)
    embed(A)=normalform(A;space=full)
    Z=embed(s.sz)
    d=BlockDecomposition(full,A->(A+Z*A*Z)/2)
    @test signature(diagonalpart(s.sz,d))==signature(Z)
    @test offdiagonalpart(s.sz,d).op===:zero
    sp=(s.sx+im*s.sy)/2; T=o.a*sp; gap=Ω-ω
    solver=EigenoperatorSolver((T=>gap,T'=>-gap))
    H0=embed((Ω/2)*s.sz)+embed(ω*o.n)
    r=schrieffer_wolff(H0+λ*g*(T+T');parameter=λ,order=2,decomposition=d,solver)
    eq(a,b)=SQT.sw_zero(a-b,full)
    @test eq(r.generator,λ*g/gap*(T-T'))
    shift=o.n*s.sz+embed(s.sz)/2+identityoperator(full)/2
    @test eq(r.effective_hamiltonian,H0+λ^2*g^2/gap*shift)
    @test r.residual.op===:zero
    drive=transform(o.a+o.adag,r)
    @test signature(drive)==signature(H0)
    @test eq(drive,embed(o.a+o.adag)+λ*g/gap*embed(s.sx)+λ^2*g^2/(2gap^2)*(o.a+o.adag)*s.sz)
    @test eq(diagonalpart(o.a+o.adag,d),embed(o.a+o.adag))
    wrong=BlockDecomposition(full,A->s.sz)
    @test_throws ArgumentError diagonalpart(Z,wrong)
end
