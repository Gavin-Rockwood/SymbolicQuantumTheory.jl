# Ordinary tensor interchange is safe only for even fermionic maps. Odd/mixed
# maps must be embedded with explicit parity strings into a shared Fock support.
function check_tensor_exchange(x::QExpr)
    models=Dict{MapObject,StateSpaceModel}();collect_finite_models!(models,x)
    x.op in (:identity,:zero) && return nothing
    (object_has_fermions(domain(x)) || object_has_fermions(codomain(x)) ||
        any(has_fermionic_structure,values(models))) || return nothing
    if haskey(models,domain(x)) && haskey(models,codomain(x))
        s=models[domain(x)];t=models[codomain(x)]
        a=finite_matrix(x,s,t)
        all(iszero,fock_parity_matrix(t)*a-a*fock_parity_matrix(s)) && return nothing
    elseif x.op in (:identity,:zero)
        return nothing
    end
    throw(ArgumentError("ordinary tensor cannot combine odd, mixed or unresolved fermionic maps; use fock_embed or an explicit Fock factorization"))
end
