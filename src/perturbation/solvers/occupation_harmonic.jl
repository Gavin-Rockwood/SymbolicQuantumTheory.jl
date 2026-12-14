function solve_time_generator(solver::HarmonicSolver{OccupationSolver},H0,rhs,decomposition;time,hbar=1,kwargs...)
    base=solver.solver; ns=base.number; full=decomposition.space
    numbers=occupation_tuple(ns)
    expand_space((H0,rhs,numbers...),full)
    tc=zero_center_series_context(time,0,full;kwargs...)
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
            rational_scalar_zero(amplitude) && continue
            gap=rational_scalar(occupation_shift(E,k)-E+hbar*frequency)
            condition=OccupationDenominator(ns,k,rebuild_occupation(ns,gap),base.levels)
            sw_condition!(conditions,condition)
            occupation_add!(out,k,(amplitude/gap)*temporal_exp(im*frequency*time),ctx)
        end
    end
    result=occupation_reconstruct(out,ns,full)
    GeneratorSolution(time_clean(result,time,full;kwargs...);denominators=conditions)
end
