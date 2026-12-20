function frame_parameters(time,parameter,hbar,full;kwargs...)
    isequal(time,parameter) && throw(ArgumentError("time and perturbation parameter must be distinct"))
    tc=zero_center_series_context(time,0,full;kwargs...); pc=zero_center_series_context(parameter,0,full;kwargs...)
    hbar isa Number && rational_scalar_zero(hbar-conj(hbar)) || throw(ArgumentError("hbar must be a real scalar"))
    (series_depends(hbar,tc) || series_depends(hbar,pc)) && throw(ArgumentError("hbar must be independent of time and the expansion parameter"))
    scalar_expression_finite(hbar) || throw(ArgumentError("hbar must be finite"))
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
    full=expand_space((H,U),space); limits=(;max_steps,max_terms,max_depth)
    frame_parameters(time,parameter,hbar,full;limits...)
    ctx=zero_center_series_context(parameter,order,full;limits...)
    clean(x)=time_clean(x,time,full;limits...)
    if U.op===:exp
        S=only(U.args)
        sc=ordered_series_coefficients(S,parameter,order,full;limits...)
        if sc[1].op===:zero && all(c->clean(c+adjoint(c)).op===:zero,sc)
            retained=ordered_series_reconstruct(sc,parameter,full)
            hc=map(clean,ordered_series_conjugate(H,retained,parameter,order,full;limits...))
            connection=zerooperator(full)
            term=differentiate(retained,time;limits...)
            for k in 0:order-1
                connection+=im*hbar*(1//factorial(big(k+1)))*term
                k==order-1 && break
                term=power_series(commutator(retained,term;space=full,limits...);parameter,order,limits...)
                term=ordered_series_reconstruct(map(clean,ordered_series_coefficients(term,parameter,order,full;limits...)),parameter,full)
            end
            cc=ordered_series_coefficients(connection,parameter,order,full;limits...)
            return ordered_series_reconstruct([clean(hc[i]+cc[i]) for i in eachindex(hc)],parameter,full)
        end
    end
    uc=ordered_series_coefficients(ordered_coefficient_normalize(U,full;limits...),parameter,order,full;limits...)
    hc=ordered_series_coefficients(ordered_coefficient_normalize(H,full;limits...),parameter,order,full;limits...)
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
    ordered_series_reconstruct(map(clean,transformed),parameter,full)
end
