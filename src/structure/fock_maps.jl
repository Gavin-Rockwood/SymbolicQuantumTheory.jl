function fock_annihilation(m::StateSpaceModel,mode::Integer)
    basis=occupation_basis(m);n=m.data.oneparticle.dimension
    1<=mode<=n && !(mode isa Bool) || throw(ArgumentError("mode outside one-particle basis"))
    fermion=m.data.policy.statistics===:fermion
    a=zeros(fermion ? Int : Float64,m.dimension,m.dimension)
    lookup=Dict(v=>i for (i,v) in enumerate(basis))
    for (column,occ) in enumerate(basis)
        occ[mode]==0 && continue
        target=ntuple(j->occ[j]-(j==mode),n)
        coefficient=fermion ? (-1)^sum(occ[1:mode-1];init=0) : sqrt(occ[mode])
        a[lookup[target],column]=coefficient
    end
    coherent_map(Symbol("a",mode),m,m,a,(:annihilation,mode))
end
fock_creation(m::StateSpaceModel,mode::Integer)=adjoint(fock_annihilation(m,mode))
fock_number(m::StateSpaceModel,mode::Integer)=fock_creation(m,mode)*fock_annihilation(m,mode)
function fock_parity_matrix(m::StateSpaceModel)
    m.construction===:tensor_unit && return ones(Int,1,1)
    if m.construction===:finite_fock
        return Matrix(LinearAlgebra.Diagonal([(-1)^sum(o) for o in occupation_basis(m)]))
    elseif m.construction===:tensor
        return foldl(LinearAlgebra.kron,(fock_parity_matrix(f) for f in m.data.factors))
    elseif m.construction in (:occurrence,:support,:dual)
        return fock_parity_matrix(m.data.parent)
    end
    throw(ArgumentError("no occupation parity grading for this model"))
end
fock_parity(m::StateSpaceModel)=coherent_map(:parity,m,m,fock_parity_matrix(m),:parity)
function operator_parity(x::QExpr,m::StateSpaceModel)
    a=finite_matrix(x,m);p=fock_parity_matrix(m)
    all(iszero,p*a-a*p) && return :even # zero is assigned even by convention
    all(iszero,p*a+a*p) && return :odd
    :mixed
end
# Ordinary tensor interchange is safe only for even fermionic maps. Odd/mixed
# maps must be embedded with explicit parity strings into a shared Fock support.
function check_tensor_exchange(x::QExpr)
    models=Dict{MapObject,StateSpaceModel}();collect_finite_models!(models,x)
    x.op in (:identity,:zero) && return nothing
    (object_has_fermions(domain(x)) || object_has_fermions(codomain(x)) ||
        any(has_fermionic_structure,values(models))) || return nothing
    if haskey(models,domain(x)) && haskey(models,codomain(x))
        s=models[domain(x)];t=models[codomain(x)]
        a=finite_matrix(x,s,t)
        all(iszero,fock_parity_matrix(t)*a-a*fock_parity_matrix(s)) && return nothing
    elseif x.op in (:identity,:zero)
        return nothing
    end
    throw(ArgumentError("ordinary tensor cannot combine odd, mixed or unresolved fermionic maps; use fock_embed or an explicit Fock factorization"))
end
function fock_embed(x::QExpr,product::StateSpaceModel,slot::Integer)
    product.construction===:tensor || throw(ArgumentError("Fock embedding requires an explicit tensor of Fock factors"))
    fs=product.data.factors
    all(f->f.construction===:finite_fock,fs) || throw(ArgumentError("every factor must be an explicit finite Fock model"))
    all(f->f.data.policy.statistics===first(fs).data.policy.statistics,fs) || throw(ArgumentError("mixed statistics tensor embedding is not yet supported"))
    1<=slot<=length(fs) && !(slot isa Bool) || throw(ArgumentError("invalid Fock factor position"))
    localmatrix=finite_matrix(x,fs[slot])
    fermion=first(fs).data.policy.statistics===:fermion
    parity=fermion ? operator_parity(x,fs[slot]) : :even
    parity===:mixed && throw(ArgumentError("split a mixed-parity operator into homogeneous components before embedding"))
    matrices=Tuple(i==slot ? localmatrix : fermion && parity===:odd && i<slot ? fock_parity_matrix(f) :
        Matrix{Int}(LinearAlgebra.I,f.dimension,f.dimension) for (i,f) in enumerate(fs))
    coherent_map(:fock_embed,product,product,foldl(LinearAlgebra.kron,matrices),(:fock_embed,x,slot))
end
function fock_swap(a::StateSpaceModel,b::StateSpaceModel)
    ba=occupation_basis(a);bb=occupation_basis(b)
    a.data.policy.statistics===b.data.policy.statistics || throw(ArgumentError("exchange requires matching statistics"))
    source=tensor_model(a,b);target=tensor_model(b,a)
    m=zeros(Int,source.dimension,source.dimension)
    for (i,oa) in enumerate(ba),(j,ob) in enumerate(bb)
        sign=a.data.policy.statistics===:fermion ? (-1)^(sum(oa)*sum(ob)) : 1
        m[(j-1)*a.dimension+i,(i-1)*b.dimension+j]=sign
    end
    coherent_map(:fock_swap,source,target,m,:fock_swap)
end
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

function fock_ket(m::StateSpaceModel,occupation)
    basis=occupation_basis(m);o=Tuple(occupation)
    all(n->n isa Integer && !(n isa Bool),o) || throw(ArgumentError("occupation labels must be concrete integers"))
    i=findfirst(==(o),basis)
    i===nothing && throw(ArgumentError("occupation is outside the declared Fock basis/cutoff"))
    v=zeros(Int,m.dimension,1);v[i,1]=1
    coherent_map(:occupation,tensor_unit_model(mapcontext(m)),m,v,(:occupation,o))
end
