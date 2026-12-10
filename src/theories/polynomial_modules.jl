"""Narrow commutative polynomial ring over Q, using existing Symbolics scalars."""
struct PolynomialRing
    id::UUID
    name::Symbol
    variables::NamedTuple
    object::MapObject
end
function PolynomialRing(name::Symbol,generators)
    ns=Tuple(generators)
    all(n->n isa Symbol,ns) && allunique(ns) || throw(ArgumentError("ring generators must be distinct symbols"))
    id=uuid4();ctx=MapContext(name;linear=true)
    variables=NamedTuple{ns}(Tuple(Symbolics.variable(Symbol(name,"_",n,"_",replace(string(id),"-"=>""))) for n in ns))
    PolynomialRing(id,name,variables,MapObject(ctx,name))
end
Base.isequal(a::PolynomialRing,b::PolynomialRing)=a.id==b.id
Base.:(==)(a::PolynomialRing,b::PolynomialRing)=isequal(a,b)
Base.hash(a::PolynomialRing,h::UInt)=hash(a.id,h)
function check_polynomial(r,x)
    any(v->isequal(v,x),values(r.variables)) && return nothing
    u=SymbolicUtils.unwrap(x)
    if u isa SymbolicUtils.BasicSymbolic
        SymbolicUtils.isconst(u) && return check_polynomial(r,SymbolicUtils.unwrap_const(u))
        TI.iscall(u) || throw(ArgumentError("foreign variable in polynomial ring"))
        op=TI.operation(u);args=Tuple(TI.arguments(u))
        if op in (+,-,*)
            foreach(v->check_polynomial(r,v),args);return nothing
        elseif op===(^) && length(args)==2
            power=SymbolicUtils.unwrap(args[2])
            power isa SymbolicUtils.BasicSymbolic && SymbolicUtils.isconst(power) && (power=SymbolicUtils.unwrap_const(power))
            power isa Integer && power>=0 || throw(ArgumentError("polynomial powers must be nonnegative integers"))
            check_polynomial(r,args[1]);return nothing
        end
        throw(ArgumentError("nonpolynomial operation in Q-polynomial adapter"))
    end
    x isa Union{Integer,Rational} || throw(ArgumentError("polynomial coefficients must be rational numbers"))
    isfinite(x) || throw(ArgumentError("nonfinite polynomial coefficient"))
    nothing
end
struct PolynomialElement
    ring::PolynomialRing
    expression::Number
    function PolynomialElement(r::PolynomialRing,x::Number)
        check_polynomial(r,x)
        value=Symbolics.simplify(Symbolics.expand(x))
        check_polynomial(r,value)
        new(r,value)
    end
end
polynomial(r::PolynomialRing,x::Number)=PolynomialElement(r,x)
function polynomial(r::PolynomialRing,x::PolynomialElement)
    x.ring==r || throw(ArgumentError("polynomial belongs to a different ring"))
    x
end
ring_generators(r::PolynomialRing)=NamedTuple{keys(r.variables)}(Tuple(polynomial(r,x) for x in values(r.variables)))
function same_ring(a,b)
    a.ring==b.ring || throw(ArgumentError("polynomial operations require the same ring"))
    a.ring
end
Base.:+(a::PolynomialElement,b::PolynomialElement)=polynomial(same_ring(a,b),a.expression+b.expression)
Base.:*(a::PolynomialElement,b::PolynomialElement)=polynomial(same_ring(a,b),a.expression*b.expression)
Base.:-(a::PolynomialElement)=polynomial(a.ring,-a.expression)
Base.:-(a::PolynomialElement,b::PolynomialElement)=a+(-b)
Base.:+(a::PolynomialElement,b::Number)=a+polynomial(a.ring,b)
Base.:+(a::Number,b::PolynomialElement)=b+a
Base.:*(a::PolynomialElement,b::Number)=a*polynomial(a.ring,b)
Base.:*(a::Number,b::PolynomialElement)=b*a
Base.:-(a::PolynomialElement,b::Number)=a+(-b)
Base.:-(a::Number,b::PolynomialElement)=a+(-b)
function Base.:^(a::PolynomialElement,n::Integer)
    n>=0 || throw(ArgumentError("polynomial inverse needs a localization, which is unsupported"))
    polynomial(a.ring,a.expression^n)
end
Base.literal_pow(::typeof(^),a::PolynomialElement,::Val{n}) where n=a^n
Base.isequal(a::PolynomialElement,b::PolynomialElement)=a.ring==b.ring && sw_scalar_zero(a.expression-b.expression)
Base.:(==)(a::PolynomialElement,b::PolynomialElement)=isequal(a,b)
Base.hash(a::PolynomialElement,h::UInt)=hash((a.ring,a.expression),h)
Base.show(io::IO,a::PolynomialElement)=print(io,a.expression," ∈ ",a.ring.name)
Base.adjoint(::PolynomialElement)=throw(ArgumentError("this polynomial ring has no declared involution"))
struct RingMap
    source::PolynomialRing
    target::PolynomialRing
    images::NamedTuple
    function RingMap(source::PolynomialRing,target::PolynomialRing,images::NamedTuple)
        Set(keys(images))==Set(keys(source.variables)) || throw(ArgumentError("one image per source-ring generator required"))
        ns=keys(source.variables)
        new(source,target,NamedTuple{ns}(Tuple(polynomial(target,images[n]) for n in ns)))
    end
end
domain(f::RingMap)=f.source
codomain(f::RingMap)=f.target
function apply_map(f::RingMap,x::PolynomialElement)
    x.ring==f.source || throw(ArgumentError("ring map input belongs to the wrong ring"))
    replacements=Dict(f.source.variables[n]=>f.images[n].expression for n in keys(f.images))
    polynomial(f.target,Symbolics.substitute(x.expression,replacements))
end
function compose(g::RingMap,f::RingMap)
    f.target==g.source || throw(ArgumentError("ring-map intermediate rings differ"))
    RingMap(f.source,g.target,map(x->apply_map(g,x),f.images))
end
identitymap(r::PolynomialRing)=RingMap(r,r,ring_generators(r))
Base.adjoint(::RingMap)=throw(ArgumentError("ring maps have no Hilbert adjoint"))
struct AffineChart
    ring::PolynomialRing
end
Base.:(==)(a::AffineChart,b::AffineChart)=a.ring==b.ring
struct CoordinateMap
    source::AffineChart
    target::AffineChart
    pullback::RingMap
    function CoordinateMap(source::AffineChart,target::AffineChart,pullback::RingMap)
        pullback.source==target.ring && pullback.target==source.ring || throw(ArgumentError("coordinate pullback must reverse the chart arrow"))
        new(source,target,pullback)
    end
end
CoordinateMap(source::AffineChart,target::AffineChart;images)=CoordinateMap(source,target,RingMap(target.ring,source.ring,images))
domain(f::CoordinateMap)=f.source
codomain(f::CoordinateMap)=f.target
pullback(f::CoordinateMap,x::PolynomialElement)=apply_map(f.pullback,x)
function compose(g::CoordinateMap,f::CoordinateMap)
    f.target==g.source || throw(ArgumentError("coordinate-map intermediate charts differ"))
    CoordinateMap(f.source,g.target,compose(f.pullback,g.pullback))
end
identitymap(c::AffineChart)=CoordinateMap(c,c,identitymap(c.ring))
Base.adjoint(::CoordinateMap)=throw(ArgumentError("coordinate pullback is contravariant, not a Hilbert adjoint"))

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
