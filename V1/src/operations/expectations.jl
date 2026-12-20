function expectation(a::QExpr,k::QExpr;model=nothing)
    model!==nothing && return model_scalar(finite_expectation(a,k,model),model)
    if k.atom!==nothing && k.atom.kind===:eigenket && isequal(a.sig,Signature(k.sig.left,k.sig.left))
        result=k.atom.data.family.expectation_hook(a,k)
        if result!==nothing
            return quantum_scalar(result)
        end
    end
    adjoint(k)*(a*k)
end
