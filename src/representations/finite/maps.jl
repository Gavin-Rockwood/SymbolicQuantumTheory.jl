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
    if x.op in (:exp,:sin,:cos)
        f=x.op===:exp ? exp : operator_trig_function(x.op)
        return finite_analytic_function(f,finite_matrix_node(only(x.args),models))
    end
    x.op===:adjoint && return adjoint(finite_matrix_node(only(x.args),models))
    x.op===:tensor && return foldl(LinearAlgebra.kron,(finite_matrix_node(a,models) for a in x.args))
    throw(ArgumentError("unsupported finite realization node $(x.op)"))
end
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
