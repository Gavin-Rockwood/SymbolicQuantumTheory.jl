"""Canonical finite matrix unit, with stable construction identity."""
function matrix_unit(m::StateSpaceModel,i::Integer,j::Integer)
    matrix_unit(m,m,i,j)
end
function matrix_unit(source::StateSpaceModel,target::StateSpaceModel,i::Integer,j::Integer)
    require_finite_basis(source);require_finite_basis(target)
    1<=i<=target.dimension && 1<=j<=source.dimension || throw(ArgumentError("matrix unit index outside model dimensions"))
    key=(:coherent,(:matrix_unit,i,j),source.object,target.object)
    raw(:atom,(),MorphismSignature(source.object,target.object);atom=QAtomic(:morphism,key,Symbol("E",i,"_",j),
        (selfadjoint=source==target && i==j,finite_source=source,finite_target=target,unit_indices=(Int(i),Int(j)))))
end
# Symbolic coefficients stay outside atoms, so substitution, series and derivatives
# see them through the ordinary AST rather than hidden mutable matrix payloads.
function realized_expression(source::StateSpaceModel,target::StateSpaceModel,a;max_terms=10000)
    require_finite_basis(source);require_finite_basis(target)
    size(a)==(target.dimension,source.dimension) || throw(ArgumentError("matrix endpoints do not match"))
    entries=map(rational_scalar,a)
    all(v->v isa Number && scalar_expression_finite(v),entries) || throw(ArgumentError("finite realization contains invalid scalar entries"))
    if source==target
        c=entries[1,1]
        all(rational_scalar_zero(entries[i,j]-(i==j ? c : 0)) for i in axes(entries,1),j in axes(entries,2)) && return c*identityoperator(source)
    end
    count(v->!rational_scalar_zero(v),entries)<=max_terms || throw(ArgumentError("finite realization exceeded max_terms"))
    out=zeromap(source.object,target.object)
    for j in axes(entries,2),i in axes(entries,1)
        rational_scalar_zero(entries[i,j]) && continue
        out+=entries[i,j]*matrix_unit(source,target,i,j)
    end
    out
end
function realized_expand(x::QExpr,m::StateSpaceModel;max_steps=100000,max_terms=10000,max_depth=256)
    all(n->n isa Integer && !(n isa Bool) && n>0,(max_steps,max_terms,max_depth)) || throw(ArgumentError("finite expansion budgets must be positive integers"))
    # Bound expression traversal before evaluating the matrix. This does not claim
    # that a step budget bounds dense linear algebra cost.
    count=Ref(0)
    function visit(a,depth)
        depth<=max_depth || throw(ArgumentError("finite normalization exceeded max_depth"))
        count[]+=1;count[]<=max_steps || throw(ArgumentError("finite normalization exceeded max_steps"))
        for arg in a.args;arg isa QExpr && visit(arg,depth+1);end
    end
    visit(x,0)
    realized_expression(m,m,finite_matrix(x,m);max_terms)
end
function finite_coefficient(v)
    v isa Complex && return finite_coefficient(real(v))+im*finite_coefficient(imag(v))
    u=SymbolicUtils.unwrap(v)
    u isa SymbolicUtils.BasicSymbolic && SymbolicUtils.isconst(u) ? SymbolicUtils.unwrap_const(u) : v
end
function finite_analytic_function(f,a)
    a=map(finite_coefficient,a)
    all(v->v isa Number && !(v isa Symbolics.Num) && !(v isa Complex{Symbolics.Num}) && isfinite(v),a) ||
        throw(ArgumentError("numeric matrix $f requires concrete finite entries; use power_series for a symbolic expansion"))
    f(Matrix(a))
end
