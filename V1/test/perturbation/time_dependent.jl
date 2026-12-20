@testset "general time-dependent unitary frames" begin
    @variables λ t ν η
    h=HilbertSpace(:frame;algebra=pauli_algebra());s=operators(h);I=identityoperator(h)
    clean(x)=SQT.time_clean(x,t,(h,))
    eq(x,y)=clean(x-y).op===:zero
    @test eq(differentiate(t*s.sx+t^2*s.sy,t),s.sx+2t*s.sy)
    A=operator(:A,h);B=operator(:B,h)
    @test expand(differentiate((A+t*B)^2,t)-(B*(A+t*B)+(A+t*B)*B)).op===:zero
    @test_throws ArgumentError differentiate(exp(A+t*B),t)
    @test eq(frame_transform(zerooperator(h),exp(-im*λ*t*s.sz);time=t,parameter=λ,order=3,hbar=η),η*λ*s.sz)
    # Nonzero zeroth-order frame, independent of the perturbation parameter.
    U=cos(ν*t)*I-im*sin(ν*t)*s.sz
    @test eq(frame_transform(zerooperator(h),U;time=t,parameter=λ,order=0),ν*s.sz)
    @test eq(frame_transform(s.sx,U;time=t,parameter=λ,order=0),cos(2ν*t)*s.sx+sin(2ν*t)*s.sy+ν*s.sz)
    @test eq(frame_transform(s.sz,I;time=t,parameter=λ,order=2),s.sz)
    @test_throws ArgumentError frame_transform(s.sz,2I;time=t,parameter=λ,order=1)
    @test_throws ArgumentError frame_transform(s.sz,I;time=λ,parameter=λ,order=1)
    @test_throws ArgumentError frame_transform(s.sz,I;time=t,parameter=λ,order=1,hbar=im)
    @test_throws ArgumentError frame_transform(s.sz,I;time=t,parameter=λ,order=1,hbar=t)
    @test_throws ArgumentError frame_transform(s.sz,I;time=t,parameter=λ,order=1,hbar=λ)
    @test_throws ArgumentError frame_transform(s.sz,I;time=t,parameter=λ,order=-1)
    # Time-varying, noncommuting generator: the derivative of exp(S) cannot be
    # replaced with exp(S)*dot(S). Compare BCH specialization to a polynomial U.
    S=im*λ*(t*s.sx+t^2*s.sy)
    direct=frame_transform(s.sz,exp(S);time=t,parameter=λ,order=3)
    polynomial=power_series(exp(S);parameter=λ,order=3)
    @test eq(direct,frame_transform(s.sz,polynomial;time=t,parameter=λ,order=3))
    # Static limit agrees with the existing similarity expansion.
    @test eq(frame_transform(s.sx,exp(im*λ*s.sz);time=t,parameter=λ,order=3),power_series(exp(im*λ*s.sz)*s.sx*exp(-im*λ*s.sz);parameter=λ,order=3))
end

@testset "harmonic time-dependent SW" begin
    @variables λ t Δ g ν η
    h=HilbertSpace(:driven_spin;algebra=pauli_algebra());s=operators(h);I=identityoperator(h)
    blocks=BlockDecomposition(((I+s.sz)/2,(I-s.sz)/2))
    sp=(s.sx+im*s.sy)/2
    solver=HarmonicSolver((sp=>Δ,sp'=>-Δ))
    H0=(Δ/2)*s.sz;H=H0+λ*g*cos(ν*t)*s.sx
    r=schrieffer_wolff(H;parameter=λ,time=t,order=2,decomposition=blocks,solver,hbar=η)
    eq(a,b)=SQT.time_clean(a-b,t,(h,)).op===:zero
    D=Δ^2-η^2*ν^2
    s1=(im*g/D)*(Δ*cos(ν*t)*s.sy-η*ν*sin(ν*t)*s.sx)
    @test eq(r.generator,λ*s1)
    @test eq(r.effective_hamiltonian,H0+(λ^2*g^2*Δ/D)*cos(ν*t)^2*s.sz)
    @test r.residual.op===:zero
    @test r.generator_coefficients[2].op===:zero
    @test isequal(r.time,t) && isequal(r.hbar,η)
    @test any(d->SQT.rational_scalar_zero(d-(Δ+η*ν)),r.denominators)
    @test any(d->SQT.rational_scalar_zero(d-(Δ-η*ν)),r.denominators)
    @test eq(transform(s.sx,r;order=1),s.sx+(2λ*g*Δ/D)*cos(ν*t)*s.sz)
    # The Hermitian circular drive isolates the sign of the frequency shift.
    rotating=H0+λ*g*(exp(im*ν*t)*sp+exp(-im*ν*t)*sp')
    rr=schrieffer_wolff(rotating;parameter=λ,time=t,order=1,decomposition=blocks,solver)
    @test eq(rr.generator,λ*g/(Δ+ν)*(exp(im*ν*t)*sp-exp(-im*ν*t)*sp'))
    @test_throws ArgumentError schrieffer_wolff(substitute(H,Dict(Δ=>1,ν=>1));parameter=λ,time=t,order=1,decomposition=blocks,solver=HarmonicSolver((sp=>1,sp'=>-1)))
    @test_throws ArgumentError schrieffer_wolff(H;parameter=λ,time=t,order=1,decomposition=blocks,solver=EigenoperatorSolver((sp=>Δ,sp'=>-Δ)))
    @test_throws ArgumentError schrieffer_wolff(H0+λ*g*exp(t^2)*s.sx;parameter=λ,time=t,order=1,decomposition=blocks,solver)
    @test_throws ArgumentError solve_time_generator(solver,t*H0,g*s.sx,blocks;time=t)
    # Multiple harmonics and products are decomposed by finite Fourier algebra.
    rhs=g*(cos(ν*t)+cos(2ν*t)*sin(ν*t))*s.sx
    sol=solve_time_generator(solver,H0,rhs,blocks;time=t)
    @test eq(commutator(H0,sol.generator)-im*differentiate(sol.generator,t),rhs)
    @test eq(sol.generator+sol.generator',zerooperator(h))
    # Independent matrix exponentials plus a centered numerical time derivative.
    matrices=Dict(s.sx=>ComplexF64[0 1;1 0],s.sy=>ComplexF64[0 -im;im 0],s.sz=>ComplexF64[1 0;0 -1])
    eye=ComplexF64[1 0;0 1]
    function mv(x,p,clock)
        if !(x isa QExpr)
            return ComplexF64(Symbolics.value(Symbolics.substitute(x,Dict(λ=>p,t=>clock,Δ=>2.3,g=>0.4,ν=>0.7,η=>1);fold=Val(true))))
        end
        haskey(matrices,x) && return matrices[x]
        x.op===:identity && return eye
        x.op===:zero && return zero(eye)
        x.op===:scale && return mv(x.args[1],p,clock)*mv(x.args[2],p,clock)
        x.op===:add && return sum(mv(v,p,clock) for v in x.args)
        x.op===:mul && return mv(x.args[1],p,clock)*mv(x.args[2],p,clock)
        x.op===:power && return mv(x.args[1],p,clock)^x.args[2]
        error("unsupported oracle node")
    end
    for clock in (0.31,0.83)
        errors=Float64[]
        for p in (0.08,0.04)
            U=exp(mv(r.generator,p,clock));eps=1e-5
            dU=(exp(mv(r.generator,p,clock+eps))-exp(mv(r.generator,p,clock-eps)))/(2eps)
            exact=U*mv(H,p,clock)*U'+im*dU*U'
            @test isapprox(U*U',eye;atol=1e-14)
            push!(errors,maximum(abs,exact-mv(r.effective_hamiltonian,p,clock)))
            @test errors[end]<0.1p^3
        end
        @test 7.5<errors[1]/errors[2]<8.5
    end
end

struct IncorrectTimeSolver end
SymbolicQuantumTheory.solve_time_generator(::IncorrectTimeSolver,H0,r,blocks;kwargs...)=r
@testset "time solver extension validation" begin
    @variables λ t
    h=HilbertSpace(:bad_time;algebra=pauli_algebra());s=operators(h);I=identityoperator(h)
    blocks=BlockDecomposition(((I+s.sz)/2,(I-s.sz)/2))
    @test_throws ArgumentError schrieffer_wolff(s.sz+λ*cos(t)*s.sx;parameter=λ,time=t,order=1,decomposition=blocks,solver=IncorrectTimeSolver())
end

@testset "harmonic occupation-dependent gaps" begin
    @variables λ t ω g ν
    h=ContinuousSpace(:harmonic_occupation);o=operators(h)
    blocks=BlockDecomposition(h,A->occupation_diagonal(A,o.n))
    solver=HarmonicSolver(OccupationSolver(o.n))
    H=ω*o.n+λ*g*cos(ν*t)*(o.a+o.adag)
    r=schrieffer_wolff(H;parameter=λ,time=t,order=2,decomposition=blocks,solver)
    expected=ω*o.n-(λ^2*g^2*ω/(ω^2-ν^2))*cos(ν*t)^2*identityoperator(h)
    @test SQT.time_clean(r.effective_hamiltonian-expected,t,(h,)).op===:zero
    @test r.residual.op===:zero
    @test all(d->d isa OccupationDenominator,r.denominators)
    @test_throws ArgumentError schrieffer_wolff(substitute(H,Dict(ω=>1,ν=>1));parameter=λ,time=t,order=1,decomposition=blocks,solver)
    h2=ContinuousSpace(:harmonic_second);b=operators(h2);ns=(o.n,b.n);full=(h,h2)
    F(f)=occupation_function(ns,f)
    energy(x,y)=5x+2y+(1//10)*x*(x-1)+(1//7)*x*y
    H0=F(energy);T=o.adag*b.a
    joint_blocks=BlockDecomposition(full,A->occupation_diagonal(A,ns))
    joint_solver=HarmonicSolver(OccupationSolver(ns))
    circular=H0+λ*g*(exp(im*t/3)*T+exp(-im*t/3)*T')
    rr=schrieffer_wolff(circular;parameter=λ,time=t,order=1,decomposition=joint_blocks,solver=joint_solver)
    expected=λ*g*(exp(im*t/3)*T*F((x,y)->1/(energy(x+1,y-1)-energy(x,y)+1//3))+
                   exp(-im*t/3)*T'*F((x,y)->1/(energy(x-1,y+1)-energy(x,y)-1//3)))
    @test SQT.time_clean(rr.generator-expected,t,full).op===:zero
    @test rr.residual.op===:zero
    @test all(d->d.shift isa Tuple,rr.denominators)
end
