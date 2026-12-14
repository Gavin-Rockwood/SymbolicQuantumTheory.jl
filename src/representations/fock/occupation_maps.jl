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
function fock_ket(m::StateSpaceModel,occupation)
    basis=occupation_basis(m);o=Tuple(occupation)
    all(n->n isa Integer && !(n isa Bool),o) || throw(ArgumentError("occupation labels must be concrete integers"))
    i=findfirst(==(o),basis)
    i===nothing && throw(ArgumentError("occupation is outside the declared Fock basis/cutoff"))
    v=zeros(Int,m.dimension,1);v[i,1]=1
    coherent_map(:occupation,tensor_unit_model(mapcontext(m)),m,v,(:occupation,o))
end
