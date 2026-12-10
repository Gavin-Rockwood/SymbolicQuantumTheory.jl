"""Differentiate scalar coefficients and ordered operator products with respect to a real symbolic variable. Time-dependent atom labels and unverified noncommuting exponential derivatives are rejected."""
function differentiate(x::Union{Number,QExpr},variable;max_steps=100000,max_terms=10000,max_depth=256)
    full=x isa QExpr ? (ismorphism(x) ? domain(x) : x.sig.left) : ()
    ctx=sw_context(variable,0,full;max_steps,max_terms,max_depth)
    x isa QExpr && check_fixed_typing(x,ctx)
    result=series_differentiate(x,ctx)
    x isa QExpr ? (ismorphism(x) ? normalform(result;max_steps,max_terms,max_depth) : sw_normal(result,full;max_steps,max_terms,max_depth)) : occupation_clean(result)
end

# Finite Fourier algebra, private to time-dependent simplification and solving.
# Frequencies and amplitudes are ordinary scalars, independent of time.
function harmonic_terms(x,time;max_terms=10000,max_steps=100000,max_depth=256)
    ctx=sw_context(time,0,();max_terms,max_steps,max_depth)
    function add!(out,frequency,amplitude)
        f=sw_scalar(frequency); a=sw_scalar(get(out,f,0)+amplitude)
        sw_scalar_zero(a) ? delete!(out,f) : (out[f]=a)
        length(out)<=max_terms || throw(ArgumentError("harmonic expansion exceeded max_terms"))
        out
    end
    function mul(a,b)
        out=Dict{Any,Any}()
        for (fa,ca) in a,(fb,cb) in b
            series_step!(ctx); add!(out,fa+fb,ca*cb)
        end
        out
    end
    function walk(v,depth=0)
        series_step!(ctx)
        depth<=max_depth || throw(ArgumentError("harmonic expansion exceeded max_depth"))
        !series_depends(v,ctx) && return Dict{Any,Any}(0=>series_evaluate(v,Dict()))
        if v isa Complex
            out=walk(real(v),depth+1)
            for (f,c) in walk(imag(v),depth+1);add!(out,f,im*c);end
            return out
        end
        u=SymbolicUtils.unwrap(v)
        TI.iscall(u) || throw(ArgumentError("expected a finite harmonic dependence on time"))
        head=TI.operation(u); args=Tuple(series_unwrap(a) for a in TI.arguments(u))
        if head===(+)
            out=Dict{Any,Any}()
            for a in args,(f,c) in walk(a,depth+1);add!(out,f,c);end
            return out
        elseif head===(*)
            return foldl(mul,(walk(a,depth+1) for a in args))
        elseif head===(/) && !series_depends(args[2],ctx)
            return Dict(f=>c/args[2] for (f,c) in walk(args[1],depth+1))
        elseif head===(^) && args[2] isa Integer && args[2]>=0
            out=Dict{Any,Any}(0=>1); base=walk(args[1],depth+1)
            for _ in 1:args[2];out=mul(out,base);end
            return out
        elseif head in (sin,cos,exp)
            arg=only(args); slope=differentiate(arg,time;max_steps,max_terms,max_depth)
            phase=sw_scalar(arg-slope*time)
            (!series_depends(slope,ctx) && !series_depends(phase,ctx)) ||
                throw(ArgumentError("harmonic phase must be affine in time"))
            out=Dict{Any,Any}()
            if head===exp
                frequency=sw_scalar(-im*slope)
                sw_scalar_zero(imag(frequency)) || throw(ArgumentError("harmonic exponent must have real frequency"))
                add!(out,real(frequency),temporal_exp(phase))
            else
                sw_scalar_zero(imag(slope)) || throw(ArgumentError("harmonic frequency must be real"))
                add!(out,slope,temporal_exp(im*phase)*(head===cos ? 1//2 : -(1//2)*im))
                add!(out,-slope,temporal_exp(-im*phase)*(head===cos ? 1//2 : (1//2)*im))
            end
            return out
        end
        throw(ArgumentError("unsupported time dependence in harmonic solver"))
    end
    walk(x)
end
temporal_exp(x)=sw_scalar_zero(real(x)) && sw_scalar_zero(imag(x)) ? 1 : exp(x)
function harmonic_expression(c,time;kwargs...)
    terms=harmonic_terms(c,time;kwargs...)
    result=0
    frequencies=sort!(collect(keys(terms));by=f->(startswith(string(f),"-"),string(f)))
    used=Set{Any}()
    for f in frequencies
        f in used && continue
        a=terms[f]
        if sw_scalar_zero(f)
            result+=a
        else
            opposite=sw_scalar(-f); b=get(terms,opposite,0)
            result+=(a+b)*cos(f*time)+im*(a-b)*sin(f*time)
            push!(used,opposite)
        end
        push!(used,f)
    end
    sw_scalar(series_evaluate(result,Dict()))
end
function time_scalar(c,time;kwargs...)
    try
        harmonic_expression(c,time;kwargs...)
    catch err
        err isa ArgumentError || rethrow()
        occursin("exceeded",sprint(showerror,err)) && rethrow()
        c # General frame transformations do not require harmonic dependence.
    end
end
function time_clean(x,time,full;kwargs...)
    value=sw_normal(x,full;kwargs...)
    value=qwalk(value) do node
        node isa QExpr && node.op===:occupation || return nothing
        rebuild_occupation(node.args[1],time_scalar(node.args[2],time;kwargs...))
    end
    out=zerooperator(full)
    for term in (value.op===:add ? value.args : (value,))
        if term.op===:scale
            c,a=term.args
            out+=time_scalar(c,time;kwargs...)*a
        else
            out+=term
        end
    end
    sw_normal(out,full;kwargs...)
end
function frame_parameters(time,parameter,hbar,full;kwargs...)
    isequal(time,parameter) && throw(ArgumentError("time and perturbation parameter must be distinct"))
    tc=sw_context(time,0,full;kwargs...); pc=sw_context(parameter,0,full;kwargs...)
    hbar isa Number && sw_scalar_zero(hbar-conj(hbar)) || throw(ArgumentError("hbar must be a real scalar"))
    (series_depends(hbar,tc) || series_depends(hbar,pc)) && throw(ArgumentError("hbar must be independent of time and the expansion parameter"))
    occupation_finite(hbar) || throw(ArgumentError("hbar must be finite"))
    nothing
end

"""
    frame_transform(H, U; time, parameter, order, hbar=1, space=nothing, kwargs...)

For |ψ′⟩=U|ψ⟩, expand U*H*U′ + im*hbar*(∂t U)*U′ through the requested
parameter order about zero. Verify both U*U′ and U′*U are identities to that order.
Differentiation acts on the series coefficients, preserving operator order.
This accepts a general unitary expression, including exp(S); it does not choose S.
"""
function frame_transform(H::QExpr,U::QExpr;time,parameter,order,hbar=1,space=nothing,
        max_steps=100000,max_terms=10000,max_depth=256)
    full=normalform_space((H,U),space); limits=(;max_steps,max_terms,max_depth)
    frame_parameters(time,parameter,hbar,full;limits...)
    ctx=sw_context(parameter,order,full;limits...)
    clean(x)=time_clean(x,time,full;limits...)
    if U.op===:exp
        S=only(U.args)
        sc=sw_coefficients(S,parameter,order,full;limits...)
        if sc[1].op===:zero && all(c->clean(c+adjoint(c)).op===:zero,sc)
            retained=sw_reconstruct(sc,parameter,full)
            hc=map(clean,sw_conjugate(H,retained,parameter,order,full;limits...))
            connection=zerooperator(full)
            term=differentiate(retained,time;limits...)
            for k in 0:order-1
                connection+=im*hbar*(1//factorial(big(k+1)))*term
                k==order-1 && break
                term=power_series(commutator(retained,term;space=full,limits...);parameter,order,limits...)
                term=sw_reconstruct(map(clean,sw_coefficients(term,parameter,order,full;limits...)),parameter,full)
            end
            cc=sw_coefficients(connection,parameter,order,full;limits...)
            return sw_reconstruct([clean(hc[i]+cc[i]) for i in eachindex(hc)],parameter,full)
        end
    end
    uc=sw_coefficients(sw_normal(U,full;limits...),parameter,order,full;limits...)
    hc=sw_coefficients(sw_normal(H,full;limits...),parameter,order,full;limits...)
    ua=map(adjoint,uc)
    for product in (series_mul(uc,ua,ctx),series_mul(ua,uc,ctx))
        for (i,c) in enumerate(product)
            expected=i==1 ? identityoperator(full) : zerooperator(full)
            clean(c-expected).op===:zero || throw(ArgumentError("frame U is not provably unitary through order $(i-1)"))
        end
    end
    duc=map(c->differentiate(c,time;limits...),uc)
    transformed=series_add(series_mul(series_mul(uc,hc,ctx),ua,ctx),
        series_scale(im*hbar,series_mul(duc,ua,ctx),ctx),ctx)
    sw_reconstruct(map(clean,transformed),parameter,full)
end

"""Analytic finite-harmonic solution of [H0,S]-im*hbar*∂t(S)=R, using declared scalar-gap eigenoperators or an OccupationSolver/TransitionSolver for time-independent H0. Selects a particular harmonic solution; excludes secular/homogeneous solutions at resonance."""
struct HarmonicSolver{S}
    solver::S
    function HarmonicSolver(solver::S) where {S}
        solver isa Union{EigenoperatorSolver,OccupationSolver,TransitionSolver} || throw(ArgumentError("unsupported harmonic solver"))
        new{S}(solver)
    end
end
HarmonicSolver(pairs::Tuple)=HarmonicSolver(EigenoperatorSolver(pairs))

"""Extension protocol for time-dependent generator equations. Custom types may return GeneratorSolution with their nonzero conditions. The SW driver independently checks the differential equation."""
function solve_time_generator(solver,H0,rhs,decomposition;time,hbar=1,kwargs...)
    ctx=sw_context(time,0,decomposition.space;kwargs...)
    (series_depends(H0,ctx) || series_depends(rhs,ctx)) && throw(ArgumentError(
        "time-dependent remainder requires HarmonicSolver or a solve_time_generator extension"))
    solve_generator(solver,H0,rhs,decomposition;kwargs...)
end
function solve_time_generator(solver::HarmonicSolver{EigenoperatorSolver},H0,rhs,decomposition;time,hbar=1,kwargs...)
    full=decomposition.space; tc=sw_context(time,0,full;kwargs...)
    series_depends(H0,tc) && throw(ArgumentError("HarmonicSolver requires time-independent H0"))
    entries=solver.solver.pairs
    isempty(entries) && throw(ArgumentError("HarmonicSolver requires declared eigenoperators"))
    clean(x)=time_clean(x,time,full;kwargs...)
    operators=QExpr[]; gaps=Any[]
    for (op,gap) in entries
        series_depends(op,tc) || series_depends(gap,tc) ?
            throw(ArgumentError("harmonic eigenoperators and gaps must be time independent")) : nothing
        t=clean(op)
        t.op===:zero && throw(ArgumentError("eigenoperator must be nonzero"))
        clean(H0*t-t*H0-gap*t).op===:zero || throw(ArgumentError("incorrect harmonic eigenoperator gap"))
        diagonalpart(t,decomposition;kwargs...).op===:zero || throw(ArgumentError("harmonic eigenoperator must be off-diagonal"))
        push!(operators,t);push!(gaps,gap)
    end
    conditions=Any[]
    coordinates=sw_coordinates(sw_terms.(operators),sw_terms(clean(rhs)),conditions)
    out=zerooperator(full)
    for (c,op,gap) in zip(coordinates,operators,gaps)
        for (frequency,amplitude) in harmonic_terms(c,time;kwargs...)
            sw_scalar_zero(amplitude) && continue
            denominator=sw_condition!(conditions,gap+hbar*frequency;reason="harmonic transition gap")
            out+=sw_scalar(amplitude*exactinv(denominator))*temporal_exp(im*frequency*time)*op
        end
    end
    GeneratorSolution(clean(out);denominators=conditions)
end

function solve_time_generator(solver::HarmonicSolver{OccupationSolver},H0,rhs,decomposition;time,hbar=1,kwargs...)
    base=solver.solver; ns=base.number; full=decomposition.space
    numbers=occupation_tuple(ns)
    normalform_space((H0,rhs,numbers...),full)
    tc=sw_context(time,0,full;kwargs...)
    series_depends(H0,tc) && throw(ArgumentError("harmonic occupation solver requires time-independent H0"))
    ctx=occupation_context(ns;kwargs...)
    z=ns isa Tuple ? map(_->0,ns) : 0
    energy=occupation_terms(H0,ctx)
    all(k->isequal(k,z),keys(energy)) || throw(ArgumentError("harmonic occupation solver requires H0=E(n)"))
    E=get(energy,z,0); remainder=occupation_terms(rhs,ctx)
    out=ns isa Tuple ? Dict{Tuple,Any}() : Dict{Int,Any}()
    conditions=Any[]
    for (k,v) in sort!(collect(remainder);by=first)
        occupation_zero(v) && continue
        isequal(k,z) && throw(ArgumentError("occupation-diagonal remainder must be retained in the blocks"))
        for (frequency,amplitude) in harmonic_terms(v,time;kwargs...)
            sw_scalar_zero(amplitude) && continue
            gap=occupation_clean(occupation_shift(E,k)-E+hbar*frequency)
            condition=OccupationDenominator(ns,k,rebuild_occupation(ns,gap),base.levels)
            sw_condition!(conditions,condition)
            occupation_add!(out,k,(amplitude/gap)*temporal_exp(im*frequency*time),ctx)
        end
    end
    result=occupation_reconstruct(out,ns,full)
    GeneratorSolution(time_clean(result,time,full;kwargs...);denominators=conditions)
end
