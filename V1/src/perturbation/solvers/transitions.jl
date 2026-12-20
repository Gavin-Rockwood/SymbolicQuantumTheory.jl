"""A term's bosonic occupation changes, Pauli excitation transitions, and harmonic frequency. Spin excitation labels are 0 (ground) and 1 (excited). `spin_changes` is final minus initial. Mode tuple order is the order supplied to transition_blocks."""
struct Transition
    occupations::Tuple
    occupation_changes::Tuple
    spins::Tuple
    spin_initial::Tuple
    spin_final::Tuple
    frequency::Any
end
function Base.getproperty(t::Transition,name::Symbol)
    name===:spin_changes && return map(-,getfield(t,:spin_final),getfield(t,:spin_initial))
    getfield(t,name)
end
Base.propertynames(::Transition,private=false)=(fieldnames(Transition)...,:spin_changes)
transition_descriptor(ctx,key,f)=Transition(ctx.occupations,key[1],ctx.spins,key[2],key[3],f)
function adjoint_transition(t)
    Transition(t.occupations,map(-,t.occupation_changes),t.spins,t.spin_final,t.spin_initial,rational_scalar(-t.frequency))
end
struct TransitionFilter{F,T}
    occupations::Tuple
    spins::Tuple
    retain::F
    time::T
end
block_time(f::TransitionFilter)=f.time
function transition_project(filter::TransitionFilter,x;kwargs...)
    ismorphism(x) && throw(ArgumentError("legacy transition filters cannot act on typed maps; use an explicit finite block decomposition"))
    ctx=transition_context(filter.occupations,filter.spins;kwargs...)
    out=Dict{Tuple,Any}()
    for (key,c) in transition_terms(x,ctx)
        harmonics=filter.time===nothing ? Dict(0=>c) : harmonic_terms(c,filter.time;kwargs...)
        for (frequency,amplitude) in harmonics
            occupation_zero(amplitude) && continue
            descriptor=transition_descriptor(ctx,key,frequency)
            keep=filter.retain(descriptor); opposite=filter.retain(adjoint_transition(descriptor))
            keep isa Bool && opposite isa Bool || throw(ArgumentError("transition selector must return Bool; use explicit symbolic equality"))
            keep==opposite || throw(ArgumentError("retained transitions must be closed under adjoint"))
            keep || continue
            phase=filter.time===nothing ? 1 : temporal_exp(im*frequency*filter.time)
            transition_add!(out,key,amplitude*phase,ctx)
        end
    end
    result=transition_reconstruct(out,ctx,x.sig.left)
    filter.time===nothing ? result : time_clean(result,filter.time,x.sig.left;kwargs...)
end
(f::TransitionFilter)(x)=transition_project(f,x)
block_apply(f::TransitionFilter,x;kwargs...)=transition_project(f,x;kwargs...)

"""
    transition_blocks(space; occupations=(), spins=(), retain, time=nothing)

Create a retained-transition projection for partial SW elimination. The predicate
receives a Transition with ordered occupation changes, spin_initial/spin_final,
spin_changes, and frequency. With `time`, finite harmonic components are selected
separately. Retention must include the identity and be closed under adjoint;
checks are performed on terms actually encountered. Symbolic detunings never
trigger implicit numeric thresholds. Arbitrary masks select operator sectors;
only suitable conserved-quantity masks define actual Hilbert-space blocks.
"""
function transition_blocks(space;occupations=(),spins=(),retain,time=nothing)
    ns,zs=transition_modes(occupations,spins)
    full=boundary(space)
    expand_space((ns...,zs...),full)
    time===nothing || zero_center_series_context(time,0,full)
    BlockDecomposition(full,TransitionFilter(ns,zs,retain,time))
end
"""The operator sector explicitly retained by a block/transition decomposition."""
retainedpart(A,decomposition;kwargs...)=diagonalpart(A,decomposition;kwargs...)
"""The complementary sector selected for perturbative elimination."""
eliminatedpart(A,decomposition;kwargs...)=offdiagonalpart(A,decomposition;kwargs...)

"""A gap for a specified bosonic/Pauli transition, including its frequency shift. `levels` are checked source occupations, not a Hilbert-space cutoff."""
struct TransitionDenominator
    transition::Transition
    gap::Any
    levels::Union{Nothing,Tuple}
end
Base.isequal(a::Transition,b::Transition)=all(n->isequal(getfield(a,n),getfield(b,n)),fieldnames(Transition))
Base.:(==)(a::Transition,b::Transition)=isequal(a,b)
Base.hash(a::Transition,h::UInt)=hash(Tuple(getfield(a,n) for n in fieldnames(Transition)),h)
Base.isequal(a::TransitionDenominator,b::TransitionDenominator)=isequal(a.transition,b.transition)&&isequal(a.gap,b.gap)&&isequal(a.levels,b.levels)
Base.:(==)(a::TransitionDenominator,b::TransitionDenominator)=isequal(a,b)
Base.hash(a::TransitionDenominator,h::UInt)=hash((a.transition,a.gap,a.levels),h)
series_depends(d::TransitionDenominator,ctx::SeriesContext)=series_depends(d.gap,ctx)||series_depends(d.transition.frequency,ctx)
function sw_condition!(conditions,d::TransitionDenominator;reason="transition gap")
    t=d.transition
    if isempty(t.occupations)
        sw_condition!(Any[],d.gap;reason)
    else
        sw_condition!(Any[],OccupationDenominator(t.occupations,t.occupation_changes,d.gap,d.levels);reason)
    end
    any(c->isequal(c,d),conditions) || push!(conditions,d)
    d
end
function Base.show(io::IO,d::TransitionDenominator)
    print(io,d.gap," ≠ 0 for occupation change ",d.transition.occupation_changes,
        ", spin change ",d.transition.spin_changes,", frequency ",d.transition.frequency)
end

"""
    TransitionSolver(; occupations=(), spins=(), levels=nothing)

Analytic solution for H0 diagonal in the specified occupations and Pauli sz basis.
For a transition source→target and occupation change k, divide its right-side
coefficient by E_target(n+k)-E_source(n). Only the eliminated remainder is solved;
retained resonant transitions introduce no division or denominator conditions.
Wrap in HarmonicSolver to add hbar*frequency to each gap. `levels` are joint tuples
of nonnegative integer source occupations, including for a single oscillator.
"""
struct TransitionSolver
    occupations::Tuple
    spins::Tuple
    levels::Union{Nothing,Tuple}
    function TransitionSolver(;occupations=(),spins=(),levels=nothing)
        ns,zs=transition_modes(occupations,spins)
        ls=levels===nothing ? nothing : Tuple(levels)
        ls===nothing || all(v->occupation_level_valid(v,ns),ls) || throw(ArgumentError("levels must be joint tuples of nonnegative source occupations"))
        new(ns,zs,ls)
    end
end
function transition_solve(solver,H0,rhs,decomposition;time=nothing,hbar=1,kwargs...)
    ismorphism(H0) && throw(ArgumentError("TransitionSolver uses legacy ladder/spin labels; use an explicit finite block decomposition and EigenoperatorSolver"))
    full=decomposition.space;ns=solver.occupations;zs=solver.spins
    expand_space((H0,rhs,ns...,zs...),full)
    ctx=transition_context(ns,zs;kwargs...)
    time===nothing || !series_depends(H0,zero_center_series_context(time,0,full;kwargs...)) || throw(ArgumentError("harmonic transition solver requires time-independent H0"))
    energy=transition_terms(H0,ctx);z=transition_zero_shift(ctx)
    all(key->key[1]==z && key[2]==key[3],keys(energy)) || throw(ArgumentError("TransitionSolver requires occupation- and spin-diagonal H0"))
    out=Dict{Tuple,Any}();conditions=Any[]
    for (key,c) in sort!(collect(transition_terms(rhs,ctx));by=first)
        k,source,target=key
        harmonics=time===nothing ? Dict(0=>c) : harmonic_terms(c,time;kwargs...)
        initial=get(energy,(z,source,source),0)
        final=get(energy,(z,target,target),0)
        delta=rational_scalar((isempty(ns) ? final : occupation_shift(final,k))-initial)
        for (frequency,amplitude) in harmonics
            occupation_zero(amplitude) && continue
            gap=rational_scalar(delta+hbar*frequency)
            descriptor=transition_descriptor(ctx,key,frequency)
            gap_expression=isempty(ns) ? gap : rebuild_occupation(ns,gap)
            sw_condition!(conditions,TransitionDenominator(descriptor,gap_expression,solver.levels))
            phase=time===nothing ? 1 : temporal_exp(im*frequency*time)
            transition_add!(out,key,(amplitude/gap)*phase,ctx)
        end
    end
    result=transition_reconstruct(out,ctx,full)
    GeneratorSolution(time===nothing ? result : time_clean(result,time,full;kwargs...);denominators=conditions)
end
solve_generator(solver::TransitionSolver,H0::QExpr,rhs::QExpr,decomposition::BlockDecomposition;kwargs...)=
    transition_solve(solver,H0,rhs,decomposition;kwargs...)
solve_time_generator(solver::HarmonicSolver{TransitionSolver},H0,rhs,decomposition;time,hbar=1,kwargs...)=
    transition_solve(solver.solver,H0,rhs,decomposition;time,hbar,kwargs...)
