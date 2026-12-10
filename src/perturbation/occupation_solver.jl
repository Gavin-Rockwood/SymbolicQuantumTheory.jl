"""
A transition gap that must be nonzero at source occupations n>=max(0,-shift).
`levels`, when supplied, records explicitly checked source levels; it does not
truncate the operator or remove the remaining formal domain condition.
"""
struct OccupationDenominator
    number::Union{QExpr,Tuple}
    shift::Union{Int,Tuple}
    gap::QExpr
    levels::Union{Nothing,Tuple}
end
series_depends(d::OccupationDenominator,ctx::SeriesContext)=series_depends(d.gap,ctx)
Base.isequal(a::OccupationDenominator,b::OccupationDenominator)=
    a.number==b.number && a.shift==b.shift && a.gap==b.gap && isequal(a.levels,b.levels)
Base.:(==)(a::OccupationDenominator,b::OccupationDenominator)=isequal(a,b)
Base.hash(d::OccupationDenominator,h::UInt)=hash((d.number,d.shift,d.gap,d.levels),h)
function Base.show(io::IO,d::OccupationDenominator)
    print(io,d.gap," ≠ 0 for n ≥ ",occupation_minimum(d.shift)," (occupation change ",d.shift,")")
end

"""
    OccupationSolver(n; levels=nothing)

Solve [E(n),S]=R for ladder words L_k*f(n), using the right-side
energy difference E(n+k)-E(n). A tuple of number operators uses vector shifts
and joint source-level tuples. Arbitrary scalar functions of n are allowed when
symbolic normalization can verify the result. `levels` optionally specifies
nonnegative integer source occupations to check for resonances. No finite matrix
truncation is introduced. Identically zero and concrete affine resonances on the
physical source domain are rejected; other gaps retain explicit nonzero conditions.
"""
struct OccupationSolver
    number::Union{QExpr,Tuple}
    levels::Union{Nothing,Tuple}
    function OccupationSolver(n::Union{QExpr,Tuple};levels=nothing)
        n isa Tuple ? occupation_numbers(n) : occupation_number(n)
        ls=levels===nothing ? nothing : Tuple(levels)
        ls===nothing || all(v->occupation_level_valid(v,n),ls) ||
            throw(ArgumentError("checked occupation levels must be nonnegative integers"))
        new(n,ls)
    end
end

function occupation_concrete(f)
    u=SymbolicUtils.unwrap(f)
    if u isa SymbolicUtils.BasicSymbolic
        SymbolicUtils.isconst(u) || return nothing
        u=SymbolicUtils.unwrap_const(u)
    end
    u isa Real && !(u isa Symbolics.Num) ? u : nothing
end
function sw_condition!(conditions,d::OccupationDenominator;reason="occupation gap")
    d.number isa Tuple && return multimode_condition!(conditions,d)
    ctx=occupation_context(d.number)
    terms=occupation_terms(d.gap,ctx)
    all(iszero,keys(terms)) || throw(ArgumentError("occupation gap must be diagonal"))
    f=get(terms,0,0)
    occupation_zero(f) && throw(ArgumentError("resonant transition: identically zero occupation gap"))
    minimum=occupation_minimum(d.shift)
    if d.levels!==nothing
        for level in d.levels
            level<minimum && continue
            occupation_zero(occupation_value(f,level)) && throw(ArgumentError(
                "resonant transition at occupation $level with change $(d.shift)"))
        end
    end
    # Certify concrete affine roots without imposing a finite cutoff.
    b=occupation_value(f,minimum)
    slope=occupation_clean(occupation_value(f,minimum+1)-b)
    if occupation_zero(f-b-slope*(OCCUPATION_COORDINATE-minimum))
        a0,b0=occupation_concrete(slope),occupation_concrete(b)
        if a0!==nothing && b0!==nothing && !iszero(a0)
            root=minimum-b0*exactinv(a0)
            root>=minimum && isinteger(root) && throw(ArgumentError(
                "resonant transition at occupation $(Int(root)) with change $(d.shift)"))
        end
    end
    any(c->isequal(c,d),conditions) || push!(conditions,d)
    d
end

function solve_generator(solver::OccupationSolver,H0::QExpr,rhs::QExpr,
                         decomposition::BlockDecomposition;kwargs...)
    ismorphism(H0) && throw(ArgumentError("OccupationSolver uses the legacy infinite-ladder representation; use finite occupation_function and EigenoperatorSolver on a finite model"))
    n=solver.number
    n isa Tuple && return solve_multimode_generator(solver,H0,rhs,decomposition;kwargs...)
    normalform_space((H0,rhs,n),decomposition.space)
    ctx=occupation_context(n;kwargs...)
    energy=occupation_terms(H0,ctx)
    all(iszero,keys(energy)) || throw(ArgumentError("OccupationSolver requires H0=E(n)"))
    E=get(energy,0,0)
    remainder=occupation_terms(rhs,ctx)
    out=Dict{Int,Any}(); conditions=Any[]
    for (k,v) in sort!(collect(remainder);by=first)
        occupation_zero(v) && continue
        k==0 && throw(ArgumentError("occupation-diagonal remainder is resonant; retain it in a block"))
        gap=occupation_clean(occupation_shift(E,k)-E)
        condition=OccupationDenominator(n,k,rebuild_occupation(n,gap),solver.levels)
        sw_condition!(conditions,condition)
        occupation_add!(out,k,v/gap,ctx)
    end
    GeneratorSolution(occupation_reconstruct(out,n,decomposition.space);denominators=conditions)
end

occupation_minimum(k::Int)=max(0,-k)
occupation_minimum(k::Tuple)=map(occupation_minimum,k)
occupation_level_valid(v,n::QExpr)=v isa Integer && !(v isa Bool) && v>=0
occupation_level_valid(v,ns::Tuple)=v isa Tuple && length(v)==length(ns) && all(i->occupation_level_valid(v[i],ns[i]),eachindex(ns))
function multimode_condition!(conditions,d)
    ns=d.number; z=map(_->0,ns)
    length(d.shift)==length(ns) || throw(ArgumentError("one shift per occupation is required"))
    terms=occupation_terms(d.gap,occupation_context(ns))
    all(k->all(iszero,k),keys(terms)) || throw(ArgumentError("occupation gap must be diagonal"))
    f=get(terms,z,0)
    occupation_zero(f) && throw(ArgumentError("resonant transition: identically zero occupation gap"))
    minimum=occupation_minimum(d.shift)
    if d.levels!==nothing
        for level in d.levels
            all(map(>=,level,minimum)) || continue
            occupation_zero(occupation_value(f,level)) && throw(ArgumentError("resonant transition at occupation $level"))
        end
    end
    occupation_zero(occupation_value(f,minimum)) && throw(ArgumentError("resonant transition at occupation $minimum"))
    # Each physical coordinate ray provides an exact affine-root check. General
    # multidimensional integer root solving remains a condition, not a claim.
    cs=occupation_coordinates(ns)
    for i in eachindex(ns)
        ray=occupation_clean(Symbolics.substitute(f,Dict(cs[j]=>minimum[j] for j in eachindex(ns) if j!=i)))
        base=occupation_value(f,minimum)
        next=Base.setindex(minimum,minimum[i]+1,i)
        slope=occupation_clean(occupation_value(f,next)-base)
        if occupation_zero(ray-base-slope*(cs[i]-minimum[i]))
            a,b=occupation_concrete(slope),occupation_concrete(base)
            if a!==nothing && b!==nothing && !iszero(a)
                root=minimum[i]-b*exactinv(a)
                root>=minimum[i] && isinteger(root) && throw(ArgumentError("resonant transition on occupation coordinate $i at $root"))
            end
        end
    end
    any(c->isequal(c,d),conditions) || push!(conditions,d)
    d
end
function solve_multimode_generator(solver,H0,rhs,decomposition;kwargs...)
    ns=solver.number; z=map(_->0,ns)
    normalform_space((H0,rhs,ns...),decomposition.space)
    ctx=occupation_context(ns;kwargs...)
    energy=occupation_terms(H0,ctx)
    all(k->all(iszero,k),keys(energy)) || throw(ArgumentError("OccupationSolver requires H0=E(n₁,…,nₘ)"))
    E=get(energy,z,0); remainder=occupation_terms(rhs,ctx)
    out=Dict{Tuple,Any}(); conditions=Any[]
    for (k,v) in sort!(collect(remainder);by=first)
        occupation_zero(v) && continue
        all(iszero,k) && throw(ArgumentError("occupation-diagonal remainder is resonant"))
        gap=occupation_clean(occupation_shift(E,k)-E)
        sw_condition!(conditions,OccupationDenominator(ns,k,rebuild_occupation(ns,gap),solver.levels))
        occupation_add!(out,k,v/gap,ctx)
    end
    GeneratorSolution(occupation_reconstruct(out,ns,decomposition.space);denominators=conditions)
end
