# Explicit occupation basis contraction; no permanent/determinant identity is
# installed as an abstract algebra relation.
function repeated_permanent(a)
    n=size(a,1)
    n==0 && return one(eltype(a))
    # Ryser's formula, O(n 2^n), bounded separately from Fock-space dimension.
    n<=20 || throw(ArgumentError("bosonic lift supports at most 20 particles per sector"))
    value=zero(eltype(a))
    for mask in 1:(1<<n)-1
        term=one(eltype(a))
        for i in 1:n
            term*=sum(a[i,j] for j in 1:n if !iszero(mask & (1<<(j-1)));init=zero(eltype(a)))
        end
        value+=(-1)^(n-count_ones(mask))*term
    end
    value
end
function fock_lift(x::QExpr,source::StateSpaceModel,target::StateSpaceModel=source)
    bs=occupation_basis(source);bt=occupation_basis(target)
    source.data.policy.statistics===target.data.policy.statistics || throw(ArgumentError("Fock lifts require matching statistics"))
    boson=source.data.policy.statistics===:boson
    boson && source.data.cutoff!=target.data.cutoff && throw(ArgumentError("bosonic functor lifts require the same total-particle cutoff"))
    boson && source.data.cutoff>20 && throw(ArgumentError("bosonic lift supports at most 20 particles per sector"))
    a=finite_matrix(x,source.data.oneparticle,target.data.oneparticle)
    out=zeros(promote_type(eltype(a),Float64),target.dimension,source.dimension)
    for (j,os) in enumerate(bs),(i,ot) in enumerate(bt)
        k=sum(os);k==sum(ot) || continue
        k==0 && (out[i,j]=1;continue)
        cols=[v for v in eachindex(os) for _ in 1:os[v]]
        rows=[v for v in eachindex(ot) for _ in 1:ot[v]]
        sub=a[rows,cols]
        out[i,j]=boson ? repeated_permanent(sub)/sqrt(prod(factorial(big(n)) for n in os)*prod(factorial(big(n)) for n in ot)) : LinearAlgebra.det(sub)
    end
    coherent_map(:Γ,source,target,out,(:fock_lift,x))
end
function fock_generator_lift(x::QExpr,m::StateSpaceModel)
    occupation_basis(m)
    a=finite_matrix(x,m.data.oneparticle)
    out=zeros(promote_type(eltype(a),Float64),m.dimension,m.dimension)
    for i in axes(a,1),j in axes(a,2)
        iszero(a[i,j]) && continue
        out+=a[i,j]*finite_matrix(fock_creation(m,i)*fock_annihilation(m,j),m)
    end
    coherent_map(:dΓ,m,m,out,(:fock_generator_lift,x))
end
function fock_factorization(whole::StateSpaceModel,left::StateSpaceModel,right::StateSpaceModel)
    bw=occupation_basis(whole);bl=occupation_basis(left);br=occupation_basis(right)
    whole.data.oneparticle==direct_sum_model(left.data.oneparticle,right.data.oneparticle) || throw(ArgumentError("whole one-particle model must be the declared ordered direct sum"))
    whole.data.policy.statistics===left.data.policy.statistics===right.data.policy.statistics || throw(ArgumentError("factorization statistics differ"))
    if whole.data.policy.statistics===:boson
        whole.data.cutoff==left.data.cutoff==right.data.cutoff || throw(ArgumentError("bosonic factorization requires matching total-particle cutoffs"))
    end
    product=tensor_model(left,right)
    m=zeros(Int,product.dimension,whole.dimension);nl=left.data.oneparticle.dimension
    il=Dict(o=>i for (i,o) in enumerate(bl));ir=Dict(o=>i for (i,o) in enumerate(br))
    for (j,o) in enumerate(bw)
        m[(il[o[1:nl]]-1)*right.dimension+ir[o[nl+1:end]],j]=1
    end
    coherent_map(:fock_factorization,whole,product,m,:fock_factorization)
end
"""Explicit finite graded phase braid. It supplies no general anyon rewrite engine."""
function phase_braid(a::StateSpaceModel,b::StateSpaceModel;degrees_a,degrees_b,phase)
    require_finite_basis(a);require_finite_basis(b)
    ctx=composite_models((a,b))
    ctx.monoidal && !ctx.symmetric || throw(ArgumentError("phase braid requires a monoidal context without an imposed symmetric swap"))
    da=Tuple(degrees_a);db=Tuple(degrees_b)
    length(da)==a.dimension && length(db)==b.dimension && all(d->d isa Integer,(da...,db...)) || throw(ArgumentError("one known integer degree per basis vector required"))
    phase isa Number && !(phase isa Symbolics.Num) && isfinite(phase) && abs2(phase)==1 || throw(ArgumentError("phase must be a concrete exactly unit-modulus number"))
    source=tensor_model(a,b);target=tensor_model(b,a)
    m=zeros(typeof(phase),source.dimension,source.dimension)
    for i in eachindex(da),j in eachindex(db)
        m[(j-1)*a.dimension+i,(i-1)*b.dimension+j]=phase^(da[i]*db[j])
    end
    coherent_map(:braid,source,target,m,(:phase_braid,da,db,phase))
end
