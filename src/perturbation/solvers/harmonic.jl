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
    ctx=zero_center_series_context(time,0,decomposition.space;kwargs...)
    (series_depends(H0,ctx) || series_depends(rhs,ctx)) && throw(ArgumentError(
        "time-dependent remainder requires HarmonicSolver or a solve_time_generator extension"))
    solve_generator(solver,H0,rhs,decomposition;kwargs...)
end
function solve_time_generator(solver::HarmonicSolver{EigenoperatorSolver},H0,rhs,decomposition;time,hbar=1,kwargs...)
    full=decomposition.space; tc=zero_center_series_context(time,0,full;kwargs...)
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
            rational_scalar_zero(amplitude) && continue
            denominator=sw_condition!(conditions,gap+hbar*frequency;reason="harmonic transition gap")
            out+=rational_scalar(amplitude*exactinv(denominator))*temporal_exp(im*frequency*time)*op
        end
    end
    GeneratorSolution(clean(out);denominators=conditions)
end
