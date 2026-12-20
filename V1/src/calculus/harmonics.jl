# Finite Fourier algebra, private to time-dependent simplification and solving.
# Frequencies and amplitudes are ordinary scalars, independent of time.
function harmonic_terms(x,time;max_terms=10000,max_steps=100000,max_depth=256)
    ctx=zero_center_series_context(time,0,();max_terms,max_steps,max_depth)
    function add!(out,frequency,amplitude)
        f=rational_scalar(frequency); a=rational_scalar(get(out,f,0)+amplitude)
        rational_scalar_zero(a) ? delete!(out,f) : (out[f]=a)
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
            phase=rational_scalar(arg-slope*time)
            (!series_depends(slope,ctx) && !series_depends(phase,ctx)) ||
                throw(ArgumentError("harmonic phase must be affine in time"))
            out=Dict{Any,Any}()
            if head===exp
                frequency=rational_scalar(-im*slope)
                rational_scalar_zero(imag(frequency)) || throw(ArgumentError("harmonic exponent must have real frequency"))
                add!(out,real(frequency),temporal_exp(phase))
            else
                rational_scalar_zero(imag(slope)) || throw(ArgumentError("harmonic frequency must be real"))
                add!(out,slope,temporal_exp(im*phase)*(head===cos ? 1//2 : -(1//2)*im))
                add!(out,-slope,temporal_exp(-im*phase)*(head===cos ? 1//2 : (1//2)*im))
            end
            return out
        end
        throw(ArgumentError("unsupported time dependence in harmonic solver"))
    end
    walk(x)
end
temporal_exp(x)=rational_scalar_zero(real(x)) && rational_scalar_zero(imag(x)) ? 1 : exp(x)
function harmonic_expression(c,time;kwargs...)
    terms=harmonic_terms(c,time;kwargs...)
    result=0
    frequencies=sort!(collect(keys(terms));by=f->(startswith(string(f),"-"),string(f)))
    used=Set{Any}()
    for f in frequencies
        f in used && continue
        a=terms[f]
        if rational_scalar_zero(f)
            result+=a
        else
            opposite=rational_scalar(-f); b=get(terms,opposite,0)
            result+=(a+b)*cos(f*time)+im*(a-b)*sin(f*time)
            push!(used,opposite)
        end
        push!(used,f)
    end
    rational_scalar(series_evaluate(result,Dict()))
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
    value=ordered_coefficient_normalize(x,full;kwargs...)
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
    ordered_coefficient_normalize(out,full;kwargs...)
end
