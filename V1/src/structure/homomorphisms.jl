"""
    AlgebraHomomorphism(source, target, images; strategy=nothing)

An explicitly checked unital homomorphism between presentations. `strategy` belongs
to the target and is used to verify source relations and self-adjoint declarations.
Failure to prove a relation is an error, not a claim of inequivalence. No global
identification of source and target is made.
"""
struct AlgebraHomomorphism
    source::AlgebraPresentation
    target::AlgebraPresentation
    images::NamedTuple
    strategy::Union{Nothing,RewriteStrategy}
    function AlgebraHomomorphism(source::AlgebraPresentation,target::AlgebraPresentation,images::NamedTuple;strategy=nothing)
        Set(keys(images))==Set(keys(source.generators)) || throw(ArgumentError("one image per generator is required"))
        strategy===nothing || (strategy isa RewriteStrategy && strategy.presentation.id==target.id) ||
            throw(ArgumentError("homomorphism strategy must belong to its target presentation"))
        source.object.context.dagger && !target.object.context.dagger &&
            throw(ArgumentError("dagger source requires a dagger target"))
        for x in values(images)
            x isa QExpr || throw(ArgumentError("homomorphism images must be expressions"))
            presentation_check(x,target)
        end
        h=new(source,target,images,strategy)
        for (name,g) in pairs(source.generators)
            g.atom.data.selfadjoint || continue
            expand(images[name]-adjoint(images[name]);strategy).op===:zero ||
                throw(ArgumentError("cannot verify self-adjoint image of $name"))
        end
        for relation in source.relations
            expand(represent(relation.left,h)-represent(relation.right,h);strategy).op===:zero ||
                throw(ArgumentError("cannot verify source relation $(relation.label) in target"))
        end
        h
    end
end
function represent(x::QExpr,h::AlgebraHomomorphism)
    presentation_check(x,h.source)
    if x.atom!==nothing
        for (name,g) in pairs(h.source.generators)
            x==g && return h.images[name]
        end
    end
    x.op===:identity && return identitymap(h.target.object)
    x.op===:zero && return zeromap(h.target.object,h.target.object)
    args=map(a->a isa QExpr ? represent(a,h) : a,x.args)
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
function compose(g::AlgebraHomomorphism,f::AlgebraHomomorphism)
    f.target.id==g.source.id || throw(ArgumentError("homomorphism presentations do not compose"))
    images=NamedTuple{keys(f.images)}(Tuple(represent(x,g) for x in values(f.images)))
    AlgebraHomomorphism(f.source,g.target,images;strategy=g.strategy)
end
