struct FreeModule
    id::UUID
    name::Symbol
    ring::PolynomialRing
    rank::Int
end
function FreeModule(r::PolynomialRing,rank::Integer;name=:M)
    rank>0 && !(rank isa Bool) || throw(ArgumentError("free module rank must be positive"))
    FreeModule(uuid4(),name,r,Int(rank))
end
Base.isequal(a::FreeModule,b::FreeModule)=a.id==b.id
Base.:(==)(a::FreeModule,b::FreeModule)=isequal(a,b)
Base.hash(a::FreeModule,h::UInt)=hash(a.id,h)
struct ModuleElement
    space::FreeModule
    coordinates::Tuple
    function ModuleElement(m::FreeModule,coordinates)
        cs=Tuple(coordinates)
        length(cs)==m.rank || throw(ArgumentError("module coordinate count differs from rank"))
        new(m,Tuple(polynomial(m.ring,c) for c in cs))
    end
end
function Base.:+(a::ModuleElement,b::ModuleElement)
    a.space==b.space || throw(ArgumentError("module elements have different carriers"))
    ModuleElement(a.space,map(+,a.coordinates,b.coordinates))
end
Base.:*(a::PolynomialElement,v::ModuleElement)=ModuleElement(v.space,Tuple(a*c for c in v.coordinates))
Base.isequal(a::ModuleElement,b::ModuleElement)=a.space==b.space && isequal(a.coordinates,b.coordinates)
Base.:(==)(a::ModuleElement,b::ModuleElement)=isequal(a,b)
Base.hash(a::ModuleElement,h::UInt)=hash((a.space,a.coordinates),h)
Base.adjoint(::ModuleElement)=throw(ArgumentError("free modules have no declared pairing or Hilbert adjoint"))
struct ModuleMap
    source::FreeModule
    target::FreeModule
    scalars::RingMap
    matrix::Tuple
    function ModuleMap(source::FreeModule,target::FreeModule,scalars::RingMap,matrix::AbstractMatrix)
        scalars.source==source.ring && scalars.target==target.ring || throw(ArgumentError("module map scalar rings do not match"))
        size(matrix)==(target.rank,source.rank) || throw(ArgumentError("module map matrix dimensions differ"))
        frozen=Tuple(Tuple(polynomial(target.ring,matrix[i,j]) for j in 1:source.rank) for i in 1:target.rank)
        new(source,target,scalars,frozen)
    end
end
domain(f::ModuleMap)=f.source
codomain(f::ModuleMap)=f.target
function apply_map(f::ModuleMap,x::ModuleElement)
    x.space==f.source || throw(ArgumentError("module-map input has the wrong carrier"))
    cs=Tuple(apply_map(f.scalars,c) for c in x.coordinates)
    ModuleElement(f.target,Tuple(foldl(+,(f.matrix[i][j]*cs[j] for j in eachindex(cs));init=polynomial(f.target.ring,0)) for i in 1:f.target.rank))
end
function compose(g::ModuleMap,f::ModuleMap)
    f.target==g.source || throw(ArgumentError("module-map intermediate carriers differ"))
    matrix=[foldl(+,(g.matrix[i][k]*apply_map(g.scalars,f.matrix[k][j]) for k in 1:f.target.rank);init=polynomial(g.target.ring,0)) for i in 1:g.target.rank,j in 1:f.source.rank]
    ModuleMap(f.source,g.target,compose(g.scalars,f.scalars),matrix)
end
identitymap(m::FreeModule)=ModuleMap(m,m,identitymap(m.ring),Matrix{Int}(LinearAlgebra.I,m.rank,m.rank))
Base.adjoint(::ModuleMap)=throw(ArgumentError("semilinear module maps have no declared Hilbert adjoint"))
function base_change(f::RingMap,m::FreeModule)
    m.ring==f.source || throw(ArgumentError("base change starts over the map's source ring"))
    key=string(f.source.id,f.target.id,Tuple(x.expression for x in values(f.images)))
    target=FreeModule(uuid5(m.id,key),Symbol(m.name,"_basechange"),f.target,m.rank)
    (target=target,map=ModuleMap(m,target,f,Matrix{Int}(LinearAlgebra.I,m.rank,m.rank)))
end
struct RestrictedModule
    scalars::RingMap
    underlying::FreeModule
end
function restrict_scalars(f::RingMap,m::FreeModule)
    m.ring==f.target || throw(ArgumentError("restriction starts over the map's target ring"))
    RestrictedModule(f,m) # No assertion that the result is finite free over the source.
end
function scalar_action(m::RestrictedModule,r::PolynomialElement,x::ModuleElement)
    x.space==m.underlying || throw(ArgumentError("wrong underlying module for scalar restriction"))
    apply_map(m.scalars,r)*x
end
Base.adjoint(::RestrictedModule)=throw(ArgumentError("scalar restriction does not supply a Hilbert pairing"))
