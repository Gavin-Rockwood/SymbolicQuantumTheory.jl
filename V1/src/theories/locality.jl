struct ObservableRegion
    id::UUID
    name::Symbol
    sites::Tuple
    algebra::AlgebraPresentation
end
function ObservableRegion(name::Symbol,sites,algebra::AlgebraPresentation)
    ss=Tuple(geometry_value(s) for s in sites)
    !isempty(ss) && allunique(ss) || throw(ArgumentError("region needs nonempty distinct site labels"))
    ObservableRegion(uuid4(),name,ss,algebra)
end
Base.:(==)(a::ObservableRegion,b::ObservableRegion)=a.id==b.id
Base.isequal(a::ObservableRegion,b::ObservableRegion)=a==b
Base.hash(a::ObservableRegion,h::UInt)=hash(a.id,h)
struct RegionInclusion
    source::ObservableRegion
    target::ObservableRegion
    map::AlgebraHomomorphism
    function RegionInclusion(source::ObservableRegion,target::ObservableRegion,map::AlgebraHomomorphism)
        issubset(Set(source.sites),Set(target.sites)) || throw(ArgumentError("region sites do not include the source"))
        map.source.id==source.algebra.id && map.target.id==target.algebra.id || throw(ArgumentError("inclusion algebras differ from region declarations"))
        isempty(source.algebra.relations) && isempty(target.algebra.relations) || throw(ArgumentError("certified inclusions currently support free presentations and injective generator renaming only"))
        images=Tuple(values(map.images));generators=Tuple(values(target.algebra.generators))
        all(x->x in generators,images) && allunique(images) || throw(ArgumentError("inclusion must injectively rename free generators"))
        if source.algebra.object.context.dagger
            all(name->source.algebra.generators[name].atom.data.selfadjoint==map.images[name].atom.data.selfadjoint,
                keys(source.algebra.generators)) || throw(ArgumentError("injective star-generator renaming must preserve self-adjointness declarations"))
        end
        new(source,target,map)
    end
end
domain(f::RegionInclusion)=f.source
codomain(f::RegionInclusion)=f.target
apply_map(f::RegionInclusion,x::QExpr)=represent(x,f.map)
function compose(g::RegionInclusion,f::RegionInclusion)
    f.target==g.source || throw(ArgumentError("region inclusions have different intermediate regions"))
    RegionInclusion(f.source,g.target,compose(g.map,f.map))
end
identitymap(r::ObservableRegion)=RegionInclusion(r,r,AlgebraHomomorphism(r.algebra,r.algebra,r.algebra.generators))
struct LocalityDeclaration
    left::RegionInclusion
    right::RegionInclusion
    presentation::AlgebraPresentation
    relations::Tuple
end
function declare_locality(left::RegionInclusion,right::RegionInclusion)
    left.target==right.target || throw(ArgumentError("locality needs inclusions into the same ambient region"))
    isempty(intersect(Set(left.source.sites),Set(right.source.sites))) || throw(ArgumentError("ordinary disjoint-region locality requires disjoint source regions"))
    p=left.target.algebra
    relations=Tuple(AlgebraRelation(a*b-b*a,zeromap(p.object,p.object);label=Symbol("locality_",i,"_",j))
        for (i,a) in enumerate(values(left.map.images)) for (j,b) in enumerate(values(right.map.images)))
    LocalityDeclaration(left,right,with_relations(p,relations),relations)
end
geometry_conditions(d::LocalityDeclaration)=(GeometryCondition(:locality_declared,(d.left.source.id,d.right.source.id)),)

"""Declared real test-function span and canonical field/momentum pairing, not a continuum representation."""
struct SmearedField
    name::Symbol
    labels::Tuple
    pairing::FrozenMatrix
    algebra::AlgebraPresentation
    q::Tuple
    p::Tuple
    leading::Tuple
end
function SmearedField(name::Symbol,labels,pairing::AbstractMatrix)
    ls=Tuple(geometry_value(l) for l in labels);n=length(ls)
    n>0 && allunique(ls) || throw(ArgumentError("test-span labels must be nonempty and distinct"))
    freeze_geometry_matrix(pairing,n,n)
    all(v->v isa Real,pairing) && pairing==transpose(pairing) || throw(ArgumentError("real symmetric test-function pairing required"))
    minimum(LinearAlgebra.eigvals(LinearAlgebra.Symmetric(float.(pairing))))>0 || throw(ArgumentError("test-function pairing must be positive definite; null quotients are unsupported"))
    names=(Tuple(Symbol("q",i) for i in 1:n)...,Tuple(Symbol("p",i) for i in 1:n)...)
    free=AlgebraPresentation(name;generators=names,dagger=true,selfadjoint=names)
    gens=Tuple(values(free.generators));q=gens[1:n];p=gens[n+1:end]
    rs=AlgebraRelation[];leading=QExpr[]
    for i in 1:n,j in 1:n
        push!(rs,AlgebraRelation(q[i]*p[j]-p[j]*q[i],im*pairing[i,j]*identitymap(free.object);label=Symbol("CCR",i,"_",j)))
        push!(leading,p[j]*q[i])
    end
    for i in 1:n,j in i+1:n
        for gs in (q,p)
            push!(rs,AlgebraRelation(gs[j]*gs[i]-gs[i]*gs[j],zeromap(free.object,free.object)))
            push!(leading,gs[j]*gs[i])
        end
    end
    SmearedField(name,ls,FrozenMatrix(pairing),with_relations(free,Tuple(rs)),q,p,Tuple(leading))
end
function smear(f::SmearedField,coefficients;kind=:field)
    cs=Tuple(coefficients)
    length(cs)==length(f.labels) && all(c->c isa Number && rational_scalar_zero(imag(c)),cs) || throw(ArgumentError("smeared real fields require one real coefficient per test-span label"))
    kind in (:field,:momentum) || throw(ArgumentError("unknown smeared field kind"))
    gens=kind===:field ? f.q : f.p
    foldl(+,(c*g for (c,g) in zip(cs,gens));init=zeromap(f.algebra.object,f.algebra.object))
end
field_strategy(f::SmearedField)=RewriteStrategy(f.algebra,Tuple(RelationRewrite(r;leading=l) for (r,l) in zip(f.algebra.relations,f.leading))...)
geometry_conditions(f::SmearedField)=(GeometryCondition(:test_function_pairing_declared,(f.labels,)),GeometryCondition(:continuum_representation_unspecified,()))
