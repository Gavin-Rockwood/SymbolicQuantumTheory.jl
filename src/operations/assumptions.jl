assumptions(x::QExpr) = x.atom!==nothing && x.atom.kind===:operator ? x.atom.data :
    x.op===:mul && isket(x.args[1]) && isbra(x.args[2]) && isequal(x.args[1],adjoint(x.args[2])) ?
    (hermitian=true,positive=true,unittrace=normalization(x.args[1])===true) : NamedTuple()
ishermitian(x::QExpr;model=nothing) = model===nothing ? (isequal(adjoint(x),x) || get(assumptions(x),:hermitian,false)) : normalform(x-adjoint(x);space=model).op===:zero
