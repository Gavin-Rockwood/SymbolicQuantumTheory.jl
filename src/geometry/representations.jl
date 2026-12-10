"""Checked realization of an abstract presentation by existing quantum operators."""
struct OperatorRepresentation
    presentation::AlgebraPresentation
    space::AbstractSpace
    images::NamedTuple
    function OperatorRepresentation(p::AlgebraPresentation,h::AbstractSpace,images::NamedTuple)
        Set(keys(images))==Set(keys(p.generators)) || throw(ArgumentError("one operator per presentation generator required"))
        all(x->x isa QExpr && !ismorphism(x) && x.sig==identityoperator(h).sig,values(images)) || throw(ArgumentError("images must be endomorphisms on the representation space"))
        r=new(p,h,images)
        for (name,g) in pairs(p.generators)
            g.atom.data.selfadjoint && normalform(images[name]-adjoint(images[name])).op!==:zero && throw(ArgumentError("image violates declared self-adjointness"))
        end
        for relation in p.relations
            normalform(represent(relation.left,r)-represent(relation.right,r)).op===:zero || throw(ArgumentError("operator images violate relation $(relation.label)"))
        end
        r
    end
end
function represent(x::QExpr,r::OperatorRepresentation)
    presentation_check(x,r.presentation)
    for (name,g) in pairs(r.presentation.generators);x==g && return r.images[name];end
    x.op===:identity && return identityoperator(r.space)
    x.op===:zero && return zerooperator(identityoperator(r.space).sig)
    x.op===:scale && return x.args[1]*represent(x.args[2],r)
    x.op===:add && return sum(represent(a,r) for a in x.args)
    x.op===:mul && return represent(x.args[1],r)*represent(x.args[2],r)
    x.op===:power && return represent(x.args[1],r)^x.args[2]
    x.op===:adjoint && return adjoint(represent(only(x.args),r))
    throw(ArgumentError("unsupported operator realization node $(x.op)"))
end
