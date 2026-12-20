function inclusion(m::StateSpaceModel,i::Integer)
    m.construction===:direct_sum || throw(ArgumentError("inclusion requires a direct-sum model"))
    require_finite_basis(m)
    1<=i<=length(m.data.summands) || throw(ArgumentError("summand index outside direct sum"))
    s=m.data.summands[i];offset=sum(x.dimension for x in m.data.summands[1:i-1];init=0)
    a=zeros(Int,m.dimension,s.dimension)
    a[offset+1:offset+s.dimension,:]=Matrix{Int}(LinearAlgebra.I,s.dimension,s.dimension)
    coherent_map(Symbol("ι",i),s,m,a,(:inclusion,i))
end
projection(m::StateSpaceModel,i::Integer)=adjoint(inclusion(m,i))
# Strict associativity/unit conventions make these identities with checked endpoints.
function associator(a::StateSpaceModel,b::StateSpaceModel,c::StateSpaceModel)
    source=tensor_model(tensor_model(a,b),c);target=tensor_model(a,tensor_model(b,c))
    source==target || error("inconsistent strict tensor construction")
    identitymap(source.object)
end
left_unitor(a::StateSpaceModel)=identitymap(tensor_model(tensor_unit_model(mapcontext(a)),a).object)
right_unitor(a::StateSpaceModel)=identitymap(tensor_model(a,tensor_unit_model(mapcontext(a))).object)
function swapmap(a::StateSpaceModel,b::StateSpaceModel)
    (has_fermionic_structure(a) || has_fermionic_structure(b)) && throw(ArgumentError("use fock_swap for fermionic exchange"))
    ctx=composite_models((a,b))
    ctx.symmetric || throw(ArgumentError("context does not declare symmetry; no implicit swap or braid"))
    require_finite_basis(a);require_finite_basis(b)
    source=tensor_model(a,b);target=tensor_model(b,a)
    m=zeros(Int,source.dimension,source.dimension)
    for i in 1:a.dimension,j in 1:b.dimension
        m[(j-1)*a.dimension+i,(i-1)*b.dimension+j]=1
    end
    coherent_map(:swap,source,target,m,:swap)
end
function dual_model(m::StateSpaceModel)
    require_finite_basis(m)
    mapcontext(m).monoidal || throw(ArgumentError("duality requires a monoidal finite realization"))
    m.construction===:dual && return m.data.parent
    o=MapObject(mapcontext(m),(:dual,m.object.key),Symbol(m.name,"*"),nothing)
    StateSpaceModel(o,o.name,:dual,nothing,m.analytic,m.dimension,m.conditions,(parent=m,))
end
function evaluation(m::StateSpaceModel)
    d=dual_model(m);source=tensor_model(d,m);unit=tensor_unit_model(mapcontext(m))
    a=zeros(Int,1,m.dimension^2)
    for i in 1:m.dimension;a[1,(i-1)*m.dimension+i]=1;end
    coherent_map(:ev,source,unit,a,:evaluation)
end
function coevaluation(m::StateSpaceModel)
    d=dual_model(m);target=tensor_model(m,d);unit=tensor_unit_model(mapcontext(m))
    a=zeros(Int,m.dimension^2,1)
    for i in 1:m.dimension;a[(i-1)*m.dimension+i,1]=1;end
    coherent_map(:coev,unit,target,a,:coevaluation)
end
function embed(x::QExpr,m::StateSpaceModel,i::Integer)
    has_fermionic_structure(m) && throw(ArgumentError("use fock_embed for parity-safe local operators"))
    m.construction===:tensor || throw(ArgumentError("embedding requires an explicit tensor factorization"))
    mapcontext(m).symmetric || throw(ArgumentError("local embedding adapter requires ordinary symmetric tensor structure"))
    fs=m.data.factors
    1<=i<=length(fs) || throw(ArgumentError("factor index outside tensor"))
    ismorphism(x) && domain(x)==codomain(x)==fs[i].object || throw(ArgumentError("local operator endpoints do not match selected occurrence"))
    foldl(tensor,(j==i ? x : identitymap(fs[j].object) for j in eachindex(fs)))
end
function sector_model(parent::StateSpaceModel,p::AbstractMatrix;basis,name=Symbol(parent.name,"_sector"))
    require_finite_basis(parent)
    n=parent.dimension
    freeze_geometry_matrix(p,n,n)
    basis isa AbstractMatrix && 0<size(basis,2)<=n || throw(ArgumentError("nonempty orthonormal sector basis required"))
    k=size(basis,2);freeze_geometry_matrix(basis,n,k)
    # Exact checks: callers must supply exact data, not an implicit tolerance.
    all(iszero,adjoint(basis)*basis-Matrix{Int}(LinearAlgebra.I,k,k)) || throw(ArgumentError("sector basis is not orthonormal"))
    all(iszero,basis*adjoint(basis)-p) || throw(ArgumentError("basis does not realize the supplied orthogonal projector"))
    frozen=FrozenMatrix(basis)
    o=MapObject(mapcontext(parent),(:projector_sector,parent.object.key,frozen),name,nothing)
    StateSpaceModel(o,name,:projector_sector,nothing,
        AnalyticStructure(:finite,:standard,nothing,:finite_complete,:all),k,parent.conditions,
        (parent=parent,basis=frozen))
end
function sector_inclusion(m::StateSpaceModel)
    m.construction===:projector_sector || throw(ArgumentError("formal sector labels do not supply inclusions/projectors"))
    coherent_map(:sector_inclusion,m,m.data.parent,materialize(m.data.basis),:sector_inclusion)
end
sector_projector(m::StateSpaceModel)=sector_inclusion(m)*adjoint(sector_inclusion(m))
