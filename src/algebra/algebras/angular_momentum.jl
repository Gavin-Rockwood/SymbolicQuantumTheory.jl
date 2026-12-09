"""Construct angular-momentum generators, with optional orbital and fixed-j constraints."""
function angular_momentum_algebra(; orbital=false, fixed_j=nothing)
    return Algebra(; generators=(:J2, :Jz, :Jplus, :Jminus),
        adjoints=(J2=:J2, Jz=:Jz, Jplus=:Jminus, Jminus=:Jplus),
        product_rule=angular_product, family_factory=angular_family,
        parameters=(orbital=orbital, fixed_j=fixed_j))
end

function angular_product(a, b)
    same_algebra_generators(a, b, angular_product) || return nothing
    h = a.atom.data.space
    na, nb = a.atom.name, b.atom.name
    na===:Jplus && nb===:Jminus && return operators(h).J2-operators(h).Jz^2+hbar*operators(h).Jz
    na===:Jminus && nb===:Jplus && return operators(h).J2-operators(h).Jz^2-hbar*operators(h).Jz
    na===:Jz && nb===:Jplus && return b*a+hbar*b
    na===:Jz && nb===:Jminus && return b*a-hbar*b
    na===:J2 && nb!==:J2 && return b*a
    return nothing
end
