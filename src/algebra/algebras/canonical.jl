"""Construct the single-degree-of-freedom canonical algebra."""
function canonical_algebra()
    return Algebra(; generators=(:a, :adag, :n, :x, :p),
        adjoints=(a=:adag, adag=:a, n=:n, x=:x, p=:p),
        product_rule=canonical_product, family_factory=canonical_family,
        representation=canonical_representation)
end

function canonical_product(a,b)
    same_algebra_generators(a, b, canonical_product) || return nothing
    special = quadrature_product(a, b)
    return special === nothing ? ladder_product(a, b) : special
end

function quadrature_product(a,b)
    h=a.atom.data.space
    a.atom.data.label===nothing && b.atom.data.label===nothing || return nothing
    u,v=a.atom.name,b.atom.name; o=operators(h); I=identityoperator(h)
    u===:p && v===:x && return b*a-im*I
    u===:n && v===:x && return b*a-im*o.p
    u===:n && v===:p && return b*a+im*o.x
    u===:x && v===:a && return b*a-I/SQRT_TWO
    u===:x && v===:adag && return b*a+I/SQRT_TWO
    u===:p && v===:a && return b*a-im*I/SQRT_TWO
    u===:p && v===:adag && return b*a-im*I/SQRT_TWO
    nothing
end

function canonical_representation(node, target)
    node.atom.data.label===nothing || return nothing
    o=operators(node.atom.data.space); name=node.atom.name
    if target===:ladder
        name===:x && return (o.a+o.adag)/SQRT_TWO
        name===:p && return (o.a-o.adag)/(im*SQRT_TWO)
        name===:n && return o.adag*o.a
    else
        name===:a && return (o.x+im*o.p)/SQRT_TWO
        name===:adag && return (o.x-im*o.p)/SQRT_TWO
        name===:n && return (o.x^2+o.p^2-identityoperator(node.sig.left))/2
    end
    nothing
end
