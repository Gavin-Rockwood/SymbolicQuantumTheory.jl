"""
    MatrixRepresentation(presentation, images; dimension=nothing, atol=0, rtol=0)

Finite unital matrix representation, checked against every defining relation and
self-adjoint generator declaration. Exact equality is the default; explicit numeric
tolerances certify only the requested numerical checks. Input matrices are copied.
"""
struct MatrixRepresentation
    presentation::AlgebraPresentation
    images::NamedTuple
    dimension::Int
    atol::Real
    rtol::Real
    function MatrixRepresentation(p::AlgebraPresentation,images::NamedTuple;dimension=nothing,atol=0,rtol=0)
        all(t->t isa Real && !(t isa Symbolics.Num) && isfinite(t) && t>=0,(atol,rtol)) ||
            throw(ArgumentError("matrix tolerances must be finite nonnegative real numbers"))
        Set(keys(images))==Set(keys(p.generators)) || throw(ArgumentError("one matrix per declared generator is required"))
        n=dimension===nothing ? (isempty(images) ? nothing : size(first(values(images)),1)) : dimension
        n isa Integer && !(n isa Bool) && n>0 || throw(ArgumentError("positive representation dimension required"))
        for m in values(images)
            m isa AbstractMatrix && size(m)==(n,n) || throw(ArgumentError("generator images must be square matrices of the chosen dimension"))
            all(v->v isa Number && !(v isa Symbolics.Num) && !(v isa Complex{Symbolics.Num}) && isfinite(v),m) ||
                throw(ArgumentError("matrix validation requires concrete finite numeric entries"))
        end
        names=keys(p.generators)
        frozen=NamedTuple{names}(Tuple(FrozenMatrix(images[k]) for k in names))
        r=new(p,frozen,n,atol,rtol)
        for (name,g) in pairs(p.generators)
            if g.atom.data.selfadjoint
                m=materialize(r.images[name])
                matrix_equal(m,adjoint(m),r) || throw(ArgumentError("image of $name violates self-adjoint declaration"))
            end
        end
        for relation in p.relations
            matrix_equal(represent(relation.left,r),represent(relation.right,r),r) ||
                throw(ArgumentError("matrix images violate defining relation $(relation.label)"))
        end
        r
    end
end
function matrix_equal(a,b,r)
    size(a)==size(b) || return false
    r.atol==0 && r.rtol==0 && return all(scalarzero, a-b)
    all(abs(a[i]-b[i])<=r.atol+r.rtol*max(abs(a[i]),abs(b[i])) for i in eachindex(a))
end
function represent(x::QExpr,r::MatrixRepresentation)
    presentation_check(x,r.presentation)
    if x.atom!==nothing
        for (name,g) in pairs(r.presentation.generators)
            x==g && return materialize(r.images[name])
        end
    end
    x.op===:zero && return zeros(Int,r.dimension,r.dimension)
    x.op===:identity && return Matrix{Int}(LinearAlgebra.I,r.dimension,r.dimension)
    x.op===:scale && return x.args[1]*represent(x.args[2],r)
    x.op===:add && return sum(represent(a,r) for a in x.args)
    x.op===:mul && return represent(x.args[1],r)*represent(x.args[2],r)
    x.op===:power && return represent(x.args[1],r)^x.args[2]
    x.op===:adjoint && return adjoint(represent(only(x.args),r))
    throw(ArgumentError("unsupported matrix realization node $(x.op)"))
end
function compose(r::MatrixRepresentation,h::AlgebraHomomorphism)
    h.target.id==r.presentation.id || throw(ArgumentError("representation does not match homomorphism target"))
    images=NamedTuple{keys(h.images)}(Tuple(represent(x,r) for x in values(h.images)))
    MatrixRepresentation(h.source,images;dimension=r.dimension,atol=r.atol,rtol=r.rtol)
end
