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
Base.isequal(a::PolynomialElement,b::PolynomialElement)=a.ring==b.ring && rational_scalar_zero(a.expression-b.expression)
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
