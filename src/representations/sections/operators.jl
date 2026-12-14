struct SectionData
    model::StateSpaceModel
    values::Tuple
end
function finite_section_model(m::StateSpaceModel)
    m.construction===:hilbert_sections && m.analytic.completion===:finite_complete ||
        throw(ArgumentError("numeric section operations require finite, trivial, standard-paired Hilbert sections"))
    m
end
function section(m::StateSpaceModel,values)
    finite_section_model(m)
    vs=Tuple(values)
    length(vs)==length(base_points(m.geometry.base)) || throw(ArgumentError("one fiber vector per base point required"))
    rows=Tuple(v isa Number ? (v,) : Tuple(v) for v in vs)
    all(v->length(v)==m.geometry.dimension,rows) || throw(ArgumentError("section fiber rank mismatch"))
    all(v->v isa Number && !(v isa Symbolics.Num) && isfinite(v),(v for row in rows for v in row)) || throw(ArgumentError("concrete finite numeric section values required"))
    m.geometry.fiber_model.scalar===:real && !all(v->v isa Real,(v for row in rows for v in row)) && throw(ArgumentError("real section values required"))
    SectionData(m,rows)
end
function point_value(s::SectionData,x)
    i=findfirst(y->isequal(y,x),base_points(s.model.geometry.base))
    i===nothing && throw(ArgumentError("point is outside the section base"))
    s.values[i]
end
point_value(::StateSpaceModel,x)=throw(ArgumentError("a section-space model has no point values; arbitrary L2 equivalence classes cannot be evaluated at points"))
section_vector(s::SectionData)=collect(Iterators.flatten(s.values))
section_weights(m::StateSpaceModel)=repeat(collect(m.analytic.measure.weights);inner=m.geometry.dimension)
function section_innerproduct(a::SectionData,b::SectionData)
    a.model==b.model || throw(ArgumentError("inner product requires the same section model"))
    sum(conj.(section_vector(a)).*section_weights(a.model).*section_vector(b))
end
function finite_section_map(name,source,target,matrix)
    finite_section_model(source);finite_section_model(target)
    source.geometry.fiber_model.scalar==target.geometry.fiber_model.scalar || throw(ArgumentError("section scalar fields differ"))
    frozen=freeze_geometry_matrix(matrix,target.dimension,source.dimension)
    source.geometry.fiber_model.scalar===:real && !all(v->v isa Real,matrix) && throw(ArgumentError("real section maps require real matrices"))
    raw(:atom,(),MorphismSignature(source.object,target.object);atom=QAtomic(:morphism,uuid4(),name,
        (selfadjoint=false,section_source=source,section_target=target,matrix=FrozenMatrix(geometry_matrix(frozen)))))
end
function multiplication_operator(m::StateSpaceModel,values;name=:M)
    finite_section_model(m)
    vs=Tuple(values);n=m.geometry.dimension
    length(vs)==length(base_points(m.geometry.base)) || throw(ArgumentError("one multiplier per site required"))
    blocks=Tuple(v isa Number ? v*Matrix{Int}(LinearAlgebra.I,n,n) : v for v in vs)
    for b in blocks;freeze_geometry_matrix(b,n,n);end
    a=zeros(promote_type(map(eltype,blocks)...),m.dimension,m.dimension)
    for (i,b) in enumerate(blocks);a[(i-1)*n+1:i*n,(i-1)*n+1:i*n]=b;end
    finite_section_map(name,m,m,a)
end
"""Kernel entries use site-major fiber coordinates; integration weights multiply source columns."""
function kernel_operator(source::StateSpaceModel,target::StateSpaceModel,kernel;name=:K)
    finite_section_model(source);finite_section_model(target)
    freeze_geometry_matrix(kernel,target.dimension,source.dimension)
    finite_section_map(name,source,target,kernel*LinearAlgebra.Diagonal(section_weights(source)))
end
kernel_operator(m::StateSpaceModel,kernel;kwargs...)=kernel_operator(m,m,kernel;kwargs...)
function section_operator_matrix(x::QExpr,source::StateSpaceModel,target::StateSpaceModel=source)
    finite_section_model(source);finite_section_model(target)
    ismorphism(x) && domain(x)==source.object && codomain(x)==target.object || throw(ArgumentError("section map endpoints do not match models"))
    section_matrix(x,Dict(source.object=>source,target.object=>target))
end
function section_matrix(x,models)
    if x.op===:atom
        hasproperty(x.atom.data,:matrix) && hasproperty(x.atom.data,:section_source) || throw(ArgumentError("morphism has no finite section action"))
        return materialize(x.atom.data.matrix)
    end
    # Recover intermediate models from immutable atomic action metadata.
    for a in x.args
        a isa QExpr && collect_section_models!(models,a)
    end
    s=models[domain(x)];t=models[codomain(x)]
    x.op===:identity && return Matrix{Int}(LinearAlgebra.I,s.dimension,s.dimension)
    x.op===:zero && return zeros(Int,t.dimension,s.dimension)
    x.op===:scale && return x.args[1]*section_matrix(x.args[2],models)
    x.op===:add && return sum(section_matrix(a,models) for a in x.args)
    x.op===:mul && return section_matrix(x.args[1],models)*section_matrix(x.args[2],models)
    x.op===:power && return section_matrix(x.args[1],models)^x.args[2]
    x.op===:adjoint && return LinearAlgebra.Diagonal(1 ./ section_weights(t))*adjoint(section_matrix(only(x.args),models))*LinearAlgebra.Diagonal(section_weights(s))
    throw(ArgumentError("unsupported finite section map operation $(x.op)"))
end
function collect_section_models!(models,x)
    if x.atom!==nothing && hasproperty(x.atom.data,:section_source)
        s=x.atom.data.section_source;t=x.atom.data.section_target
        models[s.object]=s;models[t.object]=t
    end
    for a in x.args;a isa QExpr && collect_section_models!(models,a);end
end
function apply_map(x::QExpr,s::SectionData;target=s.model)
    v=section_operator_matrix(x,s.model,target)*section_vector(s)
    n=target.geometry.dimension
    section(target,Tuple(Tuple(v[(i-1)*n+1:i*n]) for i in eachindex(base_points(target.geometry.base))))
end
# Formal quantum expressions inherit declarations, not analytic domain proofs.
function geometry_conditions(x::QExpr)
    if !ismorphism(x)
        return Tuple(unique(c for h in scope(x) for c in geometry_conditions(h)))
    end
    models=Dict{MapObject,StateSpaceModel}()
    collect_section_models!(models,x)
    collect_finite_models!(models,x)
    conditions=GeometryCondition[c for m in values(models) for c in geometry_conditions(m)]
    Tuple(unique(collect_local_conditions!(conditions,x)))
end
