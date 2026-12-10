# Copy mutable input matrices into immutable data. Each evaluation returns fresh storage.
struct FrozenMatrix
    data::Tuple
    rows::Int
    columns::Int
end
FrozenMatrix(m::AbstractMatrix)=FrozenMatrix(Tuple(vec(copy(m))),size(m,1),size(m,2))
materialize(m::FrozenMatrix)=reshape(collect(m.data),m.rows,m.columns)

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
            normalform(images[name]-adjoint(images[name]);strategy).op===:zero ||
                throw(ArgumentError("cannot verify self-adjoint image of $name"))
        end
        for relation in source.relations
            normalform(represent(relation.left,h)-represent(relation.right,h);strategy).op===:zero ||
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
function compose(r::MatrixRepresentation,h::AlgebraHomomorphism)
    h.target.id==r.presentation.id || throw(ArgumentError("representation does not match homomorphism target"))
    images=NamedTuple{keys(h.images)}(Tuple(represent(x,r) for x in values(h.images)))
    MatrixRepresentation(h.source,images;dimension=r.dimension,atol=r.atol,rtol=r.rtol)
end
