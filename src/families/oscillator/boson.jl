"""Construct the bosonic ladder algebra, including labeled modes."""
function boson_algebra()
    return Algebra(; generators=(:a, :adag, :n), adjoints=(a=:adag, adag=:a, n=:n),
        product_rule=boson_product,generator_notation=boson_notation,ladder_basis=(:a,:adag,:n))
end

modeoperators(h::AbstractSpace,label) = (a=generator(h,:a;label),adag=generator(h,:adag;label),n=generator(h,:n;label))

function boson_notation(name,latex)
    name===:adag || return nothing
    (label=math_hat("a",latex)*(latex ? "^{\\dagger}" : "†"),scripted=true)
end

function boson_product(a, b)
    same_algebra_generators(a, b, boson_product) || return nothing
    return ladder_product(a, b)
end

function ladder_product(a, b)
    h = a.atom.data.space
    na, nb = a.atom.name, b.atom.name
    ia,ib=a.atom.data.label,b.atom.data.label
    if na===:a && nb===:adag
        d=ia===nothing && ib===nothing ? 1 : delta(ia,ib)
        return generator(h,:adag;label=ib)*generator(h,:a;label=ia)+d*identityoperator(h)
    end
    na===:adag && nb===:a && isequal(ia,ib) && return generator(h,:n;label=ia)
    if isequal(ia,ib)
        na===:n && nb===:a && return b*a-b
        na===:n && nb===:adag && return b*a+b
    end
    na===nb && na in (:a,:adag) && structuralkey(a)>structuralkey(b) && return b*a
    return nothing
end
