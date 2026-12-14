# Same clean process and project environment for each run. The load timing
# includes `using` but excludes Julia process startup and first-use compilation.
load=@timed @eval using SymbolicQuantumTheory
@eval using Symbolics: @variables
@eval begin
    @variables λ t
    H=ContinuousSpace(:bench_oscillator); o=operators(H)
    xmode=modeoperators(H,Index(:i,CountingMeasure(1:2)))
    A=operator(:A,H); B=operator(:B,H)
    spin=HilbertSpace(:bench_spin;algebra=pauli_algebra()); p=operators(spin)
    I=identityoperator(spin)
    U=((1-λ^2*t^2)/(1+λ^2*t^2))*I-((2im*λ*t)/(1+λ^2*t^2))*p.sz
    M=finite_hilbert_model(:bench_finite,2)
    X=finite_map(:X,M,M,[0 1;1 0]); Z=finite_map(:Z,M,M,[1 0;0 -1])
    sites=DiscreteBase(1:3)
    bundle=Bundle(:bench_section,sites;fiber_model=FiberModel(1;pairing=:standard),role=:wavefunction,triviality=:trivial)
    sections=hilbert_sections(bundle;measure=measure_on(sites,CountingMeasure(1:3);weights=(1,2,3)))
    V=section(sections,(1,2,3)); K=kernel_operator(sections,[1 2 0;0 1 1;3 0 1])
    function measure_case(name,f,n)
        f(); f()
        timing=Float64[]; bytes=Int[]
        for _ in 1:9
            GC.gc()
            r=@timed for _ in 1:n; f(); end
            push!(timing,r.time*1000/n); push!(bytes,r.bytes÷n)
        end
        sort!(timing); sort!(bytes)
        ms(t)=round(t;digits=4)
        println(name," ",ms(timing[5])," ms (middle spread ",ms(timing[3]),"–",ms(timing[7]),
            ") ",bytes[5]," bytes")
    end
end
println("Julia ",VERSION," | package load ",round(load.time;digits=4)," s ",load.bytes," bytes")
@eval begin
    measure_case("labeled basis rewrite",()->rewrite(xmode.a+o.x+o.n;basis=:ladder),20)
    measure_case("ordered fourth power",()->expand((A+B)^4),10)
    measure_case("finite realization",()->expand((X+Z)^3;space=M),10)
    measure_case("weighted section application",()->section_innerproduct(V,apply_map(K,V)),15)
    measure_case("rational frame",()->frame_transform(p.sx,U;time=t,parameter=λ,order=2),1)
end
