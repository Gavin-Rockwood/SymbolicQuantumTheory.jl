"""Require an executable finite orthonormal realization, not merely a dimension declaration."""
function require_finite_basis(m::StateSpaceModel)
    m.dimension isa Integer && m.dimension>0 || throw(ArgumentError("known positive finite dimension required"))
    if m.construction in (:finite_hilbert,:tensor_unit,:projector_sector,:finite_fock)
        return m
    elseif m.construction in (:occurrence,:support,:dual)
        require_finite_basis(m.data.parent);return m
    elseif m.construction in (:tensor,:direct_sum)
        fs=m.construction===:tensor ? m.data.factors : m.data.summands
        foreach(require_finite_basis,fs);return m
    elseif m.construction===:hilbert_sections && m.analytic.completion===:finite_complete
        m.geometry.fiber_model.scalar===:complex || throw(ArgumentError("finite coherent maps currently require complex Hilbert realizations"))
        all(isone,m.analytic.measure.weights) || throw(ArgumentError("weighted sections require section_operator_matrix or an explicit orthonormal basis conversion"))
        return m
    end
    throw(ArgumentError("no finite orthonormal realization; use finite_hilbert_model or a supported construction"))
end
"""A typed QExpr with an immutable, finite orthonormal matrix realization."""
function finite_map(name::Symbol,source::StateSpaceModel,target::StateSpaceModel,matrix)
    require_finite_basis(source);require_finite_basis(target)
    freeze_geometry_matrix(matrix,target.dimension,source.dimension)
    raw(:atom,(),MorphismSignature(source.object,target.object);atom=QAtomic(:morphism,uuid4(),name,
        (selfadjoint=false,finite_source=source,finite_target=target,matrix=FrozenMatrix(matrix))))
end
# Canonical derived maps reconstruct with the same structural identity. Arbitrary
# user finite_map declarations remain fresh even when their matrices happen to agree.
function coherent_map(name,source,target,matrix,construction)
    x=finite_map(name,source,target,matrix)
    raw(:atom,(),x.sig;atom=QAtomic(:morphism,(:coherent,construction,source.object,target.object),name,x.atom.data))
end
function collect_finite_models!(models,x)
    if x.atom!==nothing && hasproperty(x.atom.data,:finite_source)
        s=x.atom.data.finite_source;t=x.atom.data.finite_target
        register_finite_model!(models,s);register_finite_model!(models,t)
    end
    for a in x.args;a isa QExpr && collect_finite_models!(models,a);end
end
function register_finite_model!(models,m)
    models[m.object]=m
    if m.construction===:tensor
        foreach(f->register_finite_model!(models,f),m.data.factors)
    end
    models
end
function finite_matrix(x::QExpr,source::StateSpaceModel,target::StateSpaceModel=source)
    require_finite_basis(source);require_finite_basis(target)
    ismorphism(x) && domain(x)==source.object && codomain(x)==target.object || throw(ArgumentError("finite realization endpoints do not match the supplied models"))
    models=Dict{MapObject,StateSpaceModel}()
    register_finite_model!(models,source);register_finite_model!(models,target)
    collect_finite_models!(models,x)
    map(finite_coefficient,finite_matrix_node(x,models))
end
function finite_object_dimension(o,models)
    haskey(models,o) && return models[o].dimension
    o.factors!==nothing && return prod(finite_object_dimension(f,models) for f in o.factors;init=1)
    throw(ArgumentError("missing finite realization for an intermediate object"))
end
function finite_matrix_node(x,models)
    if x.op===:atom
        hasproperty(x.atom.data,:finite_source) || throw(ArgumentError("morphism has no finite realization"))
        if hasproperty(x.atom.data,:unit_indices)
            a=zeros(Int,x.atom.data.finite_target.dimension,x.atom.data.finite_source.dimension)
            i,j=x.atom.data.unit_indices;a[i,j]=1
            return a
        end
        return materialize(x.atom.data.matrix)
    end
    x.op===:identity && return Matrix{Int}(LinearAlgebra.I,finite_object_dimension(domain(x),models),finite_object_dimension(domain(x),models))
    x.op===:zero && return zeros(Int,finite_object_dimension(codomain(x),models),finite_object_dimension(domain(x),models))
    x.op===:scale && return x.args[1]*finite_matrix_node(x.args[2],models)
    x.op===:add && return sum(finite_matrix_node(a,models) for a in x.args)
    x.op===:mul && return finite_matrix_node(x.args[1],models)*finite_matrix_node(x.args[2],models)
    x.op===:power && return finite_matrix_node(x.args[1],models)^x.args[2]
    x.op===:exp && return finite_exponential(finite_matrix_node(only(x.args),models))
    x.op===:adjoint && return adjoint(finite_matrix_node(only(x.args),models))
    x.op===:tensor && return foldl(LinearAlgebra.kron,(finite_matrix_node(a,models) for a in x.args))
    throw(ArgumentError("unsupported finite realization node $(x.op)"))
end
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
function finite_trace(x,m)
    require_finite_basis(m)
    LinearAlgebra.tr(finite_matrix(x,m))
end
function finite_partialtrace(x,m,factors)
    require_finite_basis(m)
    m.construction===:tensor || throw(ArgumentError("partial trace requires an explicit tensor factorization"))
    fs=m.data.factors
    ids=factors isa Integer ? (factors,) : Tuple(factors)
    all(i->i isa Integer && !(i isa Bool) && 1<=i<=length(fs),ids) && allunique(ids) || throw(ArgumentError("trace factors must be distinct valid positions in the supplied tensor model"))
    a=finite_matrix(x,m)
    isempty(ids) && return x
    length(ids)==length(fs) && return LinearAlgebra.tr(a)
    kept=Tuple(i for i in eachindex(fs) if !(i in ids))
    target=tensor_model((fs[i] for i in kept)...)
    dims=Tuple(f.dimension for f in fs)
    kd=Tuple(dims[i] for i in kept);td=Tuple(dims[i] for i in ids)
    out=zeros(eltype(a),target.dimension,target.dimension)
    lin(indices,ds)=foldl((n,p)->(n-1)*p[2]+p[1],zip(indices,ds);init=1)
    for r in CartesianIndices(kd),c in CartesianIndices(kd),t in CartesianIndices(td)
        ri=ones(Int,length(fs));ci=ones(Int,length(fs))
        for (j,i) in enumerate(kept);ri[i]=r[j];ci[i]=c[j];end
        for (j,i) in enumerate(ids);ri[i]=t[j];ci[i]=t[j];end
        out[lin(Tuple(r),kd),lin(Tuple(c),kd)]+=a[lin(ri,dims),lin(ci,dims)]
    end
    coherent_map(:partialtrace,target,target,out,(:partialtrace,x,ids))
end
