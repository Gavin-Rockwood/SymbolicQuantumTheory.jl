"""Vector fiber specification. Pairing is :none, :declared, or standard Euclidean/Hermitian."""
struct FiberModel
    dimension::Union{Nothing,Int}
    scalar::Symbol
    pairing::Symbol
end
function FiberModel(dimension=nothing;scalar=:complex,pairing=:none)
    dimension===nothing || (dimension isa Integer && !(dimension isa Bool) && dimension>0) ||
        throw(ArgumentError("fiber rank must be positive or unspecified"))
    scalar in (:real,:complex) || throw(ArgumentError("only real and complex vector fibers are supported"))
    pairing in (:none,:standard,:declared) || throw(ArgumentError("unsupported fiber pairing"))
    FiberModel(dimension,scalar,pairing)
end
"""
    Bundle(name, base; fiber_model, role=:unspecified, triviality=:unspecified, context)

Geometric vector-bundle declaration. The legacy `dimension`/`algebra` keywords
remain adapters; an algebra is not inferred from geometry.
"""
struct Bundle
    id::UUID
    name::Symbol
    base::AbstractBase
    fiber_model::FiberModel
    role::Symbol
    triviality::Symbol
    context::MapContext
    legacy_algebra::Algebra
    conditions::Tuple
end
function Bundle(name::Symbol,base::AbstractBase;dimension=nothing,fiber_model=nothing,
        role=:unspecified,triviality=:unspecified,context=nothing,algebra=Algebra())
    fiber_model===nothing || dimension===nothing || throw(ArgumentError("specify fiber_model or legacy dimension, not both"))
    legacy=fiber_model===nothing
    fm=legacy ? FiberModel(dimension;pairing=:declared) : fiber_model
    fm isa FiberModel || throw(ArgumentError("expected FiberModel"))
    role in (:unspecified,:classical_field,:wavefunction,:local_state,:state_family) || throw(ArgumentError("unknown bundle role"))
    triviality in (:unspecified,:trivial,:nontrivial_declared) || throw(ArgumentError("unknown triviality declaration"))
    ctx=context===nothing ? MapContext(name;linear=true,dagger=fm.pairing!==:none,monoidal=true) : context
    ctx isa MapContext && ctx.linear || throw(ArgumentError("vector-bundle section context must be linear"))
    fm.pairing!==:none && !ctx.dagger && throw(ArgumentError("paired fiber realization requires a dagger context"))
    cs=GeometryCondition[]
    fm.pairing===:declared && push!(cs,GeometryCondition(:inner_product_declared,()))
    triviality===:unspecified && push!(cs,GeometryCondition(:transition_data_unspecified,()))
    triviality===:nontrivial_declared && push!(cs,GeometryCondition(:transition_data_required,()))
    legacy && push!(cs,GeometryCondition(:legacy_quantum_fiber_assumption,()))
    Bundle(uuid4(),name,base,fm,role,triviality,ctx,algebra,Tuple(cs))
end
Base.isequal(a::Bundle,b::Bundle)=a.id==b.id
Base.:(==)(a::Bundle,b::Bundle)=isequal(a,b)
Base.hash(a::Bundle,h::UInt)=hash(a.id,h)
geometry_conditions(b::Bundle)=b.conditions
fiber_rank(b::Bundle)=b.fiber_model.dimension
# Compatibility properties; the algebra remains an explicit legacy attachment.
function Base.getproperty(b::Bundle,name::Symbol)
    name===:dimension && return getfield(b,:fiber_model).dimension
    name===:algebra && return getfield(b,:legacy_algebra)
    getfield(b,name)
end

struct BundleMap
    source::Bundle
    target::Bundle
    base_map::BaseMap
    matrices::Tuple
    identity::Bool
end
function freeze_geometry_matrix(m,rows,columns)
    m isa AbstractMatrix && size(m)==(rows,columns) || throw(ArgumentError("fiber matrix dimensions do not match"))
    all(v->v isa Number && !(v isa Symbolics.Num) && !(v isa Complex{Symbolics.Num}) && isfinite(v),m) ||
        throw(ArgumentError("finite geometric maps require concrete finite numeric matrices"))
    Tuple(Tuple(m[i,j] for j in 1:columns) for i in 1:rows)
end
geometry_matrix(t)= [t[i][j] for i in eachindex(t),j in eachindex(first(t))]
function BundleMap(source::Bundle,target::Bundle,base_map::BaseMap,matrices)
    domain(base_map)==source.base && codomain(base_map)==target.base || throw(ArgumentError("bundle map does not cover the supplied base map"))
    source.triviality===:trivial && target.triviality===:trivial || throw(ArgumentError("finite fiber matrices require explicit trivializations"))
    n=source.fiber_model.dimension;m=target.fiber_model.dimension
    n!==nothing && m!==nothing || throw(ArgumentError("finite fiber ranks required"))
    source.fiber_model.scalar==target.fiber_model.scalar || throw(ArgumentError("fiber scalar fields differ"))
    ms=Tuple(matrices)
    length(ms)==length(base_points(source.base)) || throw(ArgumentError("one fiber matrix per source point required"))
    frozen=Tuple(freeze_geometry_matrix(a,m,n) for a in ms)
    source.fiber_model.scalar===:real && !all(v->v isa Real,(v for a in frozen for row in a for v in row)) &&
        throw(ArgumentError("real fiber maps require real entries"))
    BundleMap(source,target,base_map,frozen,false)
end
domain(f::BundleMap)=f.source
codomain(f::BundleMap)=f.target
identitymap(b::Bundle)=BundleMap(b,b,identitymap(b.base),(),true)
geometry_conditions(f::BundleMap)=Tuple(unique((geometry_conditions(f.source)...,geometry_conditions(f.target)...,geometry_conditions(f.base_map)...)))
function fiber_matrix(f::BundleMap,point)
    check_point(f.source.base,point)
    f.source.dimension===nothing && throw(ArgumentError("finite fiber rank required"))
    f.identity && return Matrix{Int}(LinearAlgebra.I,f.source.dimension,f.source.dimension)
    i=findfirst(x->isequal(x,point),base_points(f.source.base))
    i===nothing && throw(ArgumentError("unresolved source point"))
    geometry_matrix(f.matrices[i])
end
function apply_fiber(f::BundleMap,point,value)
    check_point(f.source.base,point)
    values=value isa Number ? (value,) : Tuple(value)
    all(v->v isa Number,values) || throw(ArgumentError("numeric fiber vector required"))
    n=f.source.dimension
    n!==nothing && length(values)==n || throw(ArgumentError("fiber vector has the wrong dimension"))
    f.source.fiber_model.scalar===:real && !all(v->v isa Real,values) && throw(ArgumentError("real fiber vector required"))
    result=f.identity ? values : Tuple(fiber_matrix(f,point)*collect(values))
    (point=apply_map(f.base_map,point),value=result)
end
function compose(g::BundleMap,f::BundleMap)
    codomain(f)==domain(g) || throw(ArgumentError("bundle maps have different intermediate bundles"))
    g.identity && return f
    f.identity && return g
    matrices=Tuple(fiber_matrix(g,apply_map(f.base_map,x))*fiber_matrix(f,x) for x in base_points(f.source.base))
    BundleMap(f.source,g.target,compose(g.base_map,f.base_map),matrices)
end
Base.adjoint(::BundleMap)=throw(ArgumentError("bundle-map adjoint requires compatible base identification and pairings; not implicit"))
