"""Complete finite block decomposition by explicit orthonormal coordinate positions."""
function BlockDecomposition(m::StateSpaceModel;blocks)
    require_finite_basis(m)
    groups=Tuple(Tuple(g) for g in blocks)
    isempty(groups) && throw(ArgumentError("supply a nonempty complete block partition"))
    flat=Tuple(i for g in groups for i in g)
    all(g->!isempty(g),groups) && all(i->i isa Integer && !(i isa Bool),flat) && sort(collect(flat))==collect(1:m.dimension) || throw(ArgumentError("blocks must partition the model's basis exactly once"))
    projectors=Tuple(coherent_map(Symbol("P",n),m,m,Matrix(LinearAlgebra.Diagonal([i in g ? 1 : 0 for i in 1:m.dimension])),(:block_projector,g)) for (n,g) in enumerate(groups))
    diagonal=x->foldl(+,(p*x*p for p in projectors))
    BlockDecomposition(m,diagonal,projectors)
end
