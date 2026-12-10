# Fixed construction identities are part of the calculus contract. A parameter
# may occur in coefficients, but not in the object being differentiated.
series_depends(x::MapObject,ctx::SeriesContext)=series_depends(x.key,ctx)
series_depends(x::FrozenMatrix,ctx::SeriesContext)=series_depends(x.data,ctx)
series_depends(x::GeometryCondition,ctx::SeriesContext)=series_depends(x.data,ctx)
series_depends(x::DiscreteBase,ctx::SeriesContext)=series_depends(x.sites,ctx)
series_depends(x::Bundle,ctx::SeriesContext)=series_depends(x.base,ctx) || series_depends(x.conditions,ctx)
series_depends(x::StateSpaceModel,ctx::SeriesContext)=series_depends(x.object,ctx) || series_depends(x.dimension,ctx) || series_depends(x.geometry,ctx) || series_depends(x.conditions,ctx) || series_depends(x.data,ctx)
function series_depends(x::AbstractSpace,ctx::SeriesContext)
    series_depends(spacekey(x),ctx) && return true
    x isa Union{HilbertSpace,ContinuousSpace} && return series_depends(space_model(x),ctx)
    x isa FockSpace && return series_depends(x.oneparticle,ctx)
    x isa SectorSpace && return series_depends(x.parent,ctx)
    x isa TensorSpace && return any(f->series_depends(f,ctx),x.factors)
    x isa Union{FiberSpace,SectionSpace} && return series_depends(x.bundle,ctx)
    false
end
function check_fixed_typing(x::QExpr,ctx)
    endpoints=ismorphism(x) ? (domain(x),codomain(x)) : (x.sig.left...,x.sig.right...)
    any(e->series_depends(e,ctx),endpoints) && throw(ArgumentError("parameter-dependent fibers/typing require explicit fixed-fiber identification or transport before calculus"))
    if x.atom!==nothing && hasproperty(x.atom.data,:finite_source)
        any(m->series_depends(m,ctx),(x.atom.data.finite_source,x.atom.data.finite_target)) &&
            throw(ArgumentError("parameter-dependent model construction requires explicit transport"))
    end
    for a in x.args;a isa QExpr && check_fixed_typing(a,ctx);end
    nothing
end

"""Canonical finite matrix unit, with stable construction identity."""
function matrix_unit(m::StateSpaceModel,i::Integer,j::Integer)
    matrix_unit(m,m,i,j)
end
function matrix_unit(source::StateSpaceModel,target::StateSpaceModel,i::Integer,j::Integer)
    require_finite_basis(source);require_finite_basis(target)
    1<=i<=target.dimension && 1<=j<=source.dimension || throw(ArgumentError("matrix unit index outside model dimensions"))
    key=(:coherent,(:matrix_unit,i,j),source.object,target.object)
    raw(:atom,(),MorphismSignature(source.object,target.object);atom=QAtomic(:morphism,key,Symbol("E",i,"_",j),
        (selfadjoint=source==target && i==j,finite_source=source,finite_target=target,unit_indices=(Int(i),Int(j)))))
end
# Symbolic coefficients stay outside atoms, so substitution, series and derivatives
# see them through the ordinary AST rather than hidden mutable matrix payloads.
function realized_expression(source::StateSpaceModel,target::StateSpaceModel,a;max_terms=10000)
    require_finite_basis(source);require_finite_basis(target)
    size(a)==(target.dimension,source.dimension) || throw(ArgumentError("matrix endpoints do not match"))
    entries=map(sw_scalar,a)
    all(v->v isa Number && occupation_finite(v),entries) || throw(ArgumentError("finite realization contains invalid scalar entries"))
    if source==target
        c=entries[1,1]
        all(sw_scalar_zero(entries[i,j]-(i==j ? c : 0)) for i in axes(entries,1),j in axes(entries,2)) && return c*identityoperator(source)
    end
    count(v->!sw_scalar_zero(v),entries)<=max_terms || throw(ArgumentError("finite realization exceeded max_terms"))
    out=zeromap(source.object,target.object)
    for j in axes(entries,2),i in axes(entries,1)
        sw_scalar_zero(entries[i,j]) && continue
        out+=entries[i,j]*matrix_unit(source,target,i,j)
    end
    out
end
function realized_normalform(x::QExpr,m::StateSpaceModel;max_steps=100000,max_terms=10000,max_depth=256)
    all(n->n isa Integer && !(n isa Bool) && n>0,(max_steps,max_terms,max_depth)) || throw(ArgumentError("normal-form budgets must be positive integers"))
    # Bound expression traversal before evaluating the matrix. This does not claim
    # that a step budget bounds dense linear algebra cost.
    count=Ref(0)
    function visit(a,depth)
        depth<=max_depth || throw(ArgumentError("finite normalization exceeded max_depth"))
        count[]+=1;count[]<=max_steps || throw(ArgumentError("finite normalization exceeded max_steps"))
        for arg in a.args;arg isa QExpr && visit(arg,depth+1);end
    end
    visit(x,0)
    realized_expression(m,m,finite_matrix(x,m);max_terms)
end
function finite_coefficient(v)
    v isa Complex && return finite_coefficient(real(v))+im*finite_coefficient(imag(v))
    u=SymbolicUtils.unwrap(v)
    u isa SymbolicUtils.BasicSymbolic && SymbolicUtils.isconst(u) ? SymbolicUtils.unwrap_const(u) : v
end
function finite_exponential(a)
    a=map(finite_coefficient,a)
    all(v->v isa Number && !(v isa Symbolics.Num) && !(v isa Complex{Symbolics.Num}) && isfinite(v),a) ||
        throw(ArgumentError("numeric matrix exponential requires concrete finite entries; expand a symbolic exponential with power_series first"))
    exp(Matrix(a))
end

"""Complete finite block decomposition by explicit orthonormal coordinate positions."""
function BlockDecomposition(m::StateSpaceModel;blocks)
    require_finite_basis(m)
    groups=Tuple(Tuple(g) for g in blocks)
    isempty(groups) && throw(ArgumentError("supply a nonempty complete block partition"))
    flat=Tuple(i for g in groups for i in g)
    all(g->!isempty(g),groups) && all(i->i isa Integer && !(i isa Bool),flat) && sort(collect(flat))==collect(1:m.dimension) || throw(ArgumentError("blocks must partition the model's basis exactly once"))
    projectors=Tuple(coherent_map(Symbol("P",n),m,m,Matrix(LinearAlgebra.Diagonal([i in g ? 1 : 0 for i in 1:m.dimension])),(:block_projector,g)) for (n,g) in enumerate(groups))
    diagonal=x->foldl(+,(p*x*p for p in projectors))
    BlockDecomposition(m,diagonal,projectors)
end

function ket(name::Symbol,m::StateSpaceModel;amplitudes,normalized=true,atol=0)
    require_finite_basis(m)
    v=collect(amplitudes)
    length(v)==m.dimension || throw(ArgumentError("one amplitude per basis vector required"))
    a=reshape(v,:,1);freeze_geometry_matrix(a,m.dimension,1)
    atol isa Real && !(atol isa Symbolics.Num) && isfinite(atol) && atol>=0 || throw(ArgumentError("atol must be concrete, finite and nonnegative"))
    normalized && abs(sum(abs2,v)-1)>atol && throw(ArgumentError("state is not unit normalized to the requested tolerance"))
    finite_map(name,tensor_unit_model(mapcontext(m)),m,a)
end
function finite_expectation(a,k,m)
    require_finite_basis(m)
    v=finite_matrix(k,tensor_unit_model(mapcontext(m)),m)
    sw_scalar(only(adjoint(v)*finite_matrix(a,m)*v))
end
function density(k::QExpr;model::StateSpaceModel)
    finite_matrix(k,tensor_unit_model(mapcontext(model)),model)
    k*adjoint(k)
end
function density(name::Symbol,m::StateSpaceModel,a::AbstractMatrix;atol=0)
    require_finite_basis(m);freeze_geometry_matrix(a,m.dimension,m.dimension)
    atol isa Real && !(atol isa Symbolics.Num) && isfinite(atol) && atol>=0 || throw(ArgumentError("atol must be concrete, finite and nonnegative"))
    maximum(abs,a-adjoint(a))<=atol && abs(LinearAlgebra.tr(a)-1)<=atol || throw(ArgumentError("density matrix must be Hermitian and have unit trace"))
    minimum(LinearAlgebra.eigvals(LinearAlgebra.Hermitian(complex.(float.(a)))))>=-atol || throw(ArgumentError("density matrix is not positive to the requested tolerance"))
    finite_map(name,m,m,a)
end
function occupation_function(m::StateSpaceModel,f::Function)
    basis=occupation_basis(m)
    values=map(o->f(o...),basis)
    all(v->v isa Number && occupation_finite(v),values) || throw(ArgumentError("occupation callback must yield finite scalars"))
    realized_expression(m,m,Matrix(LinearAlgebra.Diagonal(collect(values))))
end
function occupation_diagonal(x::QExpr,m::StateSpaceModel;max_terms=10000,kwargs...)
    occupation_basis(m)
    a=finite_matrix(x,m)
    realized_expression(m,m,Matrix(LinearAlgebra.Diagonal(LinearAlgebra.diag(a)));max_terms)
end

# Model-explicit queries leave the existing legacy predicate meanings unchanged.
function finite_kind(x,m,kind)
    require_finite_basis(m)
    ismorphism(x) || return false
    kind===:isoperator && return domain(x)==codomain(x)==m.object
    unit=tensor_unit_model(mapcontext(m)).object
    kind===:isket && return domain(x)==unit && codomain(x)==m.object
    kind===:isbra && return domain(x)==m.object && codomain(x)==unit
    kind===:isscalar && return domain(x)==codomain(x)==unit
    false
end
function finite_overlap(a,b,m)
    unit=tensor_unit_model(mapcontext(m))
    va=finite_matrix(a,unit,m);vb=finite_matrix(b,unit,m)
    finite_coefficient(sw_scalar(only(adjoint(va)*vb)))
end
function finite_normalization(x,m)
    norm=finite_overlap(x,x,m)
    norm isa Symbolics.Num && return nothing
    norm isa Complex{Symbolics.Num} && return nothing
    isone(norm)
end
