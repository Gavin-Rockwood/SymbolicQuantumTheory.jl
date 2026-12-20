quantum_scalar(c::Number) = c*IDENTITY
quantum_scalar(c::QExpr) = islegacy_scalar(c) ? c : throw(ArgumentError("a state rule must return a scalar on the legacy empty boundary"))
quantum_scalar(c) = throw(ArgumentError("a state rule must return a scalar"))
function model_scalar(c::Number,m)
    unit=tensorunit(mapcontext(m))
    c*identitymap(unit)
end

# Recognize a central prefix without confusing an ordinary operator product
# with a scalar coefficient. Scope still includes the coefficient's operands.
function scalar_prefix(x)
    x.op===:mul && islegacy_scalar(x.args[1]) && !islegacy_scalar(x) ? x.args : (IDENTITY,x)
end
function scalar_factors!(factors,x)
    if x.op===:mul && all(islegacy_scalar,x.args)
        foreach(a->scalar_factors!(factors,a),x.args)
    else
        push!(factors,x)
    end
    factors
end
function central_product(a,b)
    if islegacy_scalar(a) && islegacy_scalar(b)
        factors=scalar_factors!(scalar_factors!(QExpr[],a),b)
        powers=Dict{QExpr,Integer}()
        for factor in factors
            base,n=factor.op===:power && factor.args[2]>0 ? factor.args : (factor,1)
            powers[base]=get(powers,base,0)+n
        end
        bases=sort!(collect(keys(powers));by=structuralkey)
        return foldl((l,r)->raw(:mul,(l,r),Signature()),(x^powers[x] for x in bases))
    end
    islegacy_scalar(b) && return b*a
    if islegacy_scalar(a)
        cb,bb=scalar_prefix(b)
        return cb===IDENTITY ? nothing : (a*cb)*bb
    end
    ca,aa=scalar_prefix(a); cb,bb=scalar_prefix(b)
    ca===IDENTITY && cb===IDENTITY && return nothing
    (ca*cb)*(aa*bb)
end

function reduce_quantum_scalar_node(x,work)
    x.op===:overlap && return reduce_overlap(x.args...,work)
    x.op===:trace && return reduce_trace(only(x.args),work)
    x.op===:resolution && return resolution_target(x.args...)
    nothing
end

qscalar(x)=throw(ArgumentError("formal quantum scalar cannot be numerically evaluated"))
function rebuild_custom_scalar(::typeof(qoverlap),args)
    a,b=args
    a isa QExpr && b isa QExpr || throw(ArgumentError("overlap operands must remain kets"))
    term=overlap(a,b)
    scalarcall(qoverlap,term.args...)
end
function rebuild_custom_scalar(::typeof(qscalar),args)
    x=only(args)
    x isa QExpr && isscalar(x) || throw(ArgumentError("expected a scalar quantum expression"))
    scalarcall(qscalar,x)
end

struct CompleteBasis
    family::EigenFamily
    measure::AbstractMeasure
    target::QExpr
end
Base.isequal(a::CompleteBasis,b::CompleteBasis) = isequal(a.family,b.family) && isequal(a.measure,b.measure) && isequal(a.target,b.target)
Base.hash(a::CompleteBasis,h::UInt) = hash((a.family,a.measure,a.target),h)

"""
    complete_basis(family, measure)

Declare that a one-coordinate family resolves the entire identity with this
measure. Pass the declaration as `complete=` to an exact `bound_sum` or
`bound_integral` of its normalized outer product. This is an explicit
assumption, not a completeness proof. Partial projectors are not accepted.
"""
function complete_basis(f::EigenFamily,m::AbstractMeasure)
    if m isa CountingMeasure
        f.orthogonal && f.convention isa UnitNorm || throw(ArgumentError("counting resolution requires an orthonormal family"))
        !isempty(m.values) && allunique(m.values) || throw(ArgumentError("complete counting domain must contain distinct labels"))
        d=dimension(f.space)
        d isa Integer && length(m.values)!=d && throw(ArgumentError("counting domain does not cover the full space dimension"))
        foreach(v->ket(f,v),m.values)
    elseif m isa ContinuousMeasure
        f.convention isa DeltaNormalized && isequal(f.convention.measure,m) ||
            throw(ArgumentError("continuous resolution requires the family's exact normalization measure"))
    else
        throw(ArgumentError("unsupported completeness measure"))
    end
    CompleteBasis(f,m,identityoperator(f.space))
end

function rebuild_resolution(i,m,body,basis::CompleteBasis)
    isequal(i.measure,m) && isequal(m,basis.measure) || throw(ArgumentError("resolution binder and declaration measures must agree"))
    k=ket(basis.family,indexvalue(i))
    body isa QExpr && isequal(body,k*adjoint(k)) ||
        throw(ArgumentError("expected the declared single-index outer product; degenerate or partial projectors are unsupported"))
    raw(:resolution,(i,m,body,basis),body.sig)
end
rebuild_resolution(i,m,body,basis) = throw(ArgumentError("expected a declaration from complete_basis"))
resolution_target(i,m,body,basis) = basis.target

"""
    collapse_scalars(expr; reduce=true, max_passes=100, max_steps=100000, max_depth=256)

Convert scalar quantum expressions to ordinary numbers or structured Symbolics
calls. Non-scalar expressions retain their endpoints. `reduce=false` preserves
formal contraction calls even when quantum rules could evaluate them.
"""
function collapse_scalars(x;reduce=true,max_passes=100,max_steps=100000,max_depth=256)
    all(v->v isa Integer && !(v isa Bool) && 0<v<=typemax(Int),(max_passes,max_steps,max_depth)) ||
        throw(ArgumentError("scalar collapse budgets must be positive integers"))
    work=SimplificationWork(0,Int(max_steps),Int(max_depth))
    value=x
    if reduce && x isa QExpr
        for pass in 1:max_passes
            next=simplification_walk(value,work) do node
                node isa QExpr ? reduce_quantum_scalar_node(node,work) : nothing
            end
            isequal(next,value) && break
            pass==max_passes && throw(ArgumentError("collapse_scalars exceeded max_passes"))
            value=next
        end
    end
    collapse_scalar_tree(value,work,0)
end

function collapse_scalar_tree(x,work,depth)
    x isa QExpr || return x
    simplify_tick!(work)
    depth<=work.max_depth || throw(ArgumentError("collapse_scalars exceeded max_depth"))
    if isscalar(x)
        x.op===:zero && return 0
        x.op in (:identity,:globalidentity) && return 1
        x.op===:overlap && return scalarcall(qoverlap,x.args...)
        x.op===:trace && return scalarcall(qtrace,only(x.args))
        x.op===:bound && return rebuild_bound(x.args[1],x.args[2],collapse_scalar_tree(x.args[3],work,depth+1))
        if x.op in (:scale,:add,:mul,:tensor,:power,:exp,:sin,:cos,:adjoint)
            args=map(a->collapse_scalar_tree(a,work,depth+1),x.args)
            all(a->a isa Number,args) || return scalarcall(qscalar,x)
            return x.op in (:scale,:mul,:tensor) ? foldl(*,args) :
                x.op===:add ? foldl(+,args) : x.op===:power ? (^)(args...) :
                x.op===:exp ? exp(only(args)) : x.op===:adjoint ? conj(only(args)) :
                operator_trig_function(x.op)(only(args))
        end
        return scalarcall(qscalar,x)
    end
    TI.iscall(x) || return x
    args=map(a->collapse_scalar_tree(a,work,depth+1),x.args)
    isequal(args,x.args) && return x
    result=if x.op===:tensor && any(a->a isa Number,args)
        scalar=prod(a for a in args if a isa Number)
        others=filter(a->a isa QExpr,args)
        scalar*foldl(tensor,others)
    else
        TI.maketerm(QExpr,TI.operation(x),args,nothing)
    end
    result isa QExpr && isequal(result.sig,x.sig) || throw(ArgumentError("scalar collapse changes signature"))
    result
end
