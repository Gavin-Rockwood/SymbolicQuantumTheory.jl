function zero_center_series_context(parameter,order,space;max_steps=100000,max_terms=10000,max_depth=256)
    # Reuse the public series engine's validation, including parameter and budget
    # contracts. Independent input makes this a cheap validation-only call.
    power_series(zerooperator(space);parameter,order,max_steps,max_terms,max_depth)
    ctx=SeriesContext(parameter,0,Int(order),(),max_steps,max_terms,max_depth,0,0,
        Dict{Any,Vector{Any}}(),true)
    space isa StateSpaceModel && series_depends(space,ctx) && throw(ArgumentError("parameter-dependent model requires explicit fixed-fiber transport"))
    ctx
end

function ordered_series_coefficients(x,parameter,order,space;kwargs...)
    ctx=zero_center_series_context(parameter,order,space;kwargs...)
    map(c->ordered_coefficient_normalize(c,space;kwargs...),series_coefficients(x,ctx))
end

function ordered_series_reconstruct(coefficients,parameter,space)
    result=zerooperator(space)
    for (i,c) in enumerate(coefficients)
        result += parameter^(i-1)*c
    end
    result
end

function ordered_series_conjugate(H,S,parameter,order,space;kwargs...)
    polynomial=power_series(exp(S)*H*exp(-S);parameter,order,kwargs...)
    ordered_series_coefficients(polynomial,parameter,order,space;kwargs...)
end
