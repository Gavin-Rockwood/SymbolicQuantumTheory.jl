"""
    MapContext(name; linear=false, dagger=false, monoidal=false, symmetric=false)

Fresh immutable context for typed maps. Capabilities are explicit declarations.
Linear contexts use the package's central real/complex Symbolics scalar system.
Monoidal contexts use ordered, strictly associated tensors. Symmetry is a separate
capability; finite swaps require an explicit finite realization.
"""
struct MapContext
    id::UUID
    name::Symbol
    linear::Bool
    dagger::Bool
    monoidal::Bool
    symmetric::Bool
end
function MapContext(name::Symbol;linear=false,dagger=false,monoidal=false,symmetric=false)
    symmetric && !monoidal && throw(ArgumentError("symmetry requires a monoidal context"))
    MapContext(uuid4(),name,linear,dagger,monoidal,symmetric)
end
Base.isequal(a::MapContext,b::MapContext)=isequal(a.id,b.id)
Base.:(==)(a::MapContext,b::MapContext)=isequal(a,b)
Base.hash(a::MapContext,h::UInt)=hash(a.id,h)

"""An abstract object in a map context; it is not a HilbertSpace."""
struct MapObject
    context::MapContext
    key::Any
    name::Symbol
    factors::Union{Nothing,Tuple}
end
MapObject(ctx::MapContext,name::Symbol)=MapObject(ctx,uuid4(),name,nothing)
Base.isequal(a::MapObject,b::MapObject)=isequal(a.context,b.context) && isequal(a.key,b.key)
Base.:(==)(a::MapObject,b::MapObject)=isequal(a,b)
Base.hash(a::MapObject,h::UInt)=hash((a.context,a.key),h)
Base.show(io::IO,x::MapObject)=print(io,x.name)

"""Typing for QExpr morphisms: domain and codomain are abstract objects."""
struct MorphismSignature
    domain::MapObject
    codomain::MapObject
    function MorphismSignature(source::MapObject,target::MapObject)
        source.context==target.context || throw(ArgumentError("map endpoints belong to different contexts"))
        new(source,target)
    end
end
Base.isequal(a::MorphismSignature,b::MorphismSignature)=a.domain==b.domain && a.codomain==b.codomain
Base.:(==)(a::MorphismSignature,b::MorphismSignature)=isequal(a,b)
Base.hash(a::MorphismSignature,h::UInt)=hash((:morphism,a.domain,a.codomain),h)

function tensorunit(ctx::MapContext)
    ctx.monoidal || throw(ArgumentError("context $(ctx.name) has no monoidal structure"))
    MapObject(ctx,(:tensor,()),:𝟙,())
end
function tensor(a::MapObject,b::MapObject,rest::MapObject...)
    a.context==b.context || throw(ArgumentError("tensor requires a common context"))
    a.context.monoidal || throw(ArgumentError("context has no monoidal structure"))
    factors=((a.factors===nothing ? (a,) : a.factors)...,
             (b.factors===nothing ? (b,) : b.factors)...)
    result=isempty(factors) ? tensorunit(a.context) : length(factors)==1 ? only(factors) :
        MapObject(a.context,(:tensor,map(x->x.key,factors)),Symbol(join(string.(map(x->x.name,factors)),"⊗")),factors)
    isempty(rest) ? result : foldl(tensor,rest;init=result)
end
