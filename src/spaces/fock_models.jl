"""Explicit occupation statistics; unsupported exchange laws are never treated as bosonic."""
struct ExchangePolicy
    statistics::Symbol
    function ExchangePolicy(statistics::Symbol)
        statistics in (:boson,:fermion) || throw(ArgumentError("supported occupation statistics are :boson and :fermion"))
        new(statistics)
    end
end
function occupations_for(modes,statistics,cutoff,max_dimension)
    result=Tuple[]
    function visit(prefix,left)
        if length(prefix)==modes
            push!(result,prefix)
            length(result)<=max_dimension || throw(ArgumentError("Fock dimension exceeds max_dimension; reduce modes/cutoff or explicitly raise the limit"))
            return
        end
        for n in 0:(statistics===:fermion ? min(1,left) : left)
            visit((prefix...,n),left-n)
        end
    end
    visit((),cutoff)
    Tuple(result)
end
function fock_model(oneparticle::StateSpaceModel;statistics=:boson,cutoff=nothing,max_dimension=1024)
    require_finite_basis(oneparticle)
    ctx=mapcontext(oneparticle)
    ctx.monoidal || throw(ArgumentError("Fock construction requires a monoidal context"))
    policy=statistics isa ExchangePolicy ? statistics : statistics isa Symbol ? ExchangePolicy(statistics) : throw(ArgumentError("statistics must be a symbol or ExchangePolicy"))
    max_dimension isa Integer && !(max_dimension isa Bool) && max_dimension>0 || throw(ArgumentError("max_dimension must be a positive integer"))
    n=oneparticle.dimension
    if policy.statistics===:fermion
        cutoff===nothing || throw(ArgumentError("fermionic Fock space uses all exterior powers; no additional cutoff is supported"))
        cap=n
    else
        cutoff isa Integer && !(cutoff isa Bool) && cutoff>=0 || throw(ArgumentError("finite bosonic Fock requires an explicit nonnegative total-particle cutoff"))
        cap=Int(cutoff)
    end
    # Avoid deep recursion and unreasonable basis construction before enumeration.
    n<=max_dimension || throw(ArgumentError("mode count exceeds max_dimension"))
    basis=occupations_for(n,policy.statistics,cap,max_dimension)
    o=MapObject(ctx,(:finite_fock,oneparticle.object.key,policy.statistics,cap),Symbol("F_",policy.statistics,"_",oneparticle.name),nothing)
    cs=(oneparticle.conditions...,GeometryCondition(:finite_fock_domain,(:all_vectors,)),
        (policy.statistics===:boson ? (GeometryCondition(:total_particle_cutoff,(cap,)),) : ())...)
    StateSpaceModel(o,o.name,:finite_fock,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),length(basis),cs,
        (oneparticle=oneparticle,policy=policy,cutoff=cap,occupations=basis))
end
function occupation_basis(m::StateSpaceModel)
    m.construction===:finite_fock || throw(ArgumentError("an explicit finite Fock model is required"))
    m.data.occupations
end
function has_fermionic_structure(m::StateSpaceModel)
    m.construction in (:finite_fock,:formal_fock) && return m.data.policy.statistics===:fermion
    m.construction in (:occurrence,:support,:dual,:projector_sector,:formal_sector) && return has_fermionic_structure(m.data.parent)
    m.construction===:tensor && return any(has_fermionic_structure,m.data.factors)
    m.construction===:direct_sum && return any(has_fermionic_structure,m.data.summands)
    false
end
function legacy_exchange_safe(h::AbstractSpace)
    h isa FockSpace && h.statistics!==:boson && throw(ArgumentError("legacy fermionic FockSpace is a declaration only; use fock_model and finite Fock operators for parity-safe calculations"))
    h isa Union{HilbertSpace,ContinuousSpace} && has_fermionic_structure(space_model(h)) && throw(ArgumentError("fermionic models cannot enter ordinary legacy signatures; use typed finite Fock maps"))
    h isa SectorSpace && legacy_exchange_safe(h.parent)
    h isa TensorSpace && foreach(legacy_exchange_safe,h.factors)
    nothing
end
function validate_legacy_exchange(sig::Signature)
    foreach(legacy_exchange_safe,(sig.left...,sig.right...))
end

# Object keys retain construction provenance so unknown abstract maps cannot
# erase a Fock grading merely by omitting numeric realization metadata.
function fermionic_key(key)
    key isa Tuple || return false
    length(key)>=3 && first(key) in (:finite_fock,:formal_fock) && return key[3]===:fermion
    any(fermionic_key,key)
end
object_has_fermions(o::MapObject)=fermionic_key(o.key)

# Legacy FockSpace keeps its formal infinite-boson meaning; inspecting it never
# invents a cutoff. Conversion to an executable model is an explicit operation.
function space_model(h::FockSpace)
    parent=support_model(h.oneparticle);policy=ExchangePolicy(h.statistics)
    o=MapObject(ordinary_tensor_context(),(:formal_fock,parent.object.key,h.statistics),Symbol("F_",parent.name),nothing)
    StateSpaceModel(o,o.name,:formal_fock,nothing,
        AnalyticStructure(:occupation,:declared,nothing,:declared,:finite_particle_core),nothing,
        (parent.conditions...,GeometryCondition(:fock_completion_declared,(h.statistics,)),
         GeometryCondition(:unbounded_fock_lifts_unsupported,())),(oneparticle=parent,policy=policy))
end
support_model(h::FockSpace)=space_model(h)
geometry_conditions(h::FockSpace)=geometry_conditions(space_model(h))
fock_model(h::FockSpace;cutoff=nothing,max_dimension=1024)=
    fock_model(support_model(h.oneparticle);statistics=h.statistics,cutoff,max_dimension)
