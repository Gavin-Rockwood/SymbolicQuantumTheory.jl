function occupation_function(m::StateSpaceModel,f::Function)
    basis=occupation_basis(m)
    values=map(o->f(o...),basis)
    all(v->v isa Number && scalar_expression_finite(v),values) || throw(ArgumentError("occupation callback must yield finite scalars"))
    realized_expression(m,m,Matrix(LinearAlgebra.Diagonal(collect(values))))
end
function occupation_diagonal(x::QExpr,m::StateSpaceModel;max_terms=10000,kwargs...)
    occupation_basis(m)
    a=finite_matrix(x,m)
    realized_expression(m,m,Matrix(LinearAlgebra.Diagonal(LinearAlgebra.diag(a)));max_terms)
end
