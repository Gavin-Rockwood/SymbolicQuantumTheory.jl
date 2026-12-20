"""Construct angular-momentum generators, with optional orbital and fixed-j constraints."""
function angular_momentum_algebra(; orbital=false, fixed_j=nothing)
    return Algebra(; generators=(:J2, :Jz, :Jplus, :Jminus),
        adjoints=(J2=:J2, Jz=:Jz, Jplus=:Jminus, Jminus=:Jplus),
        product_rule=angular_product, family_factory=angular_family,
        families=(angular_momentum=h -> angular_family(h, :angular_momentum),),
        parameters=(orbital=orbital, fixed_j=fixed_j),generator_notation=angular_notation)
end

function angular_notation(name,latex)
    name===:J2 && return (label=math_hat("J",latex)*(latex ? "^{2}" : "²"),scripted=true)
    suffix=get((Jz="z",Jplus="+",Jminus="-"),name,nothing)
    suffix===nothing && return nothing
    (label=math_hat("J",latex)*(latex ? "_{"*suffix*"}" : "_"*suffix),scripted=false)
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
