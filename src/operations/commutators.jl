"""
    commutator(A, B; space=nothing, kwargs...)

Compute the normal form of `A*B - B*A`. Both operands must be endomorphisms.
The default ambient space is the union of their supports; `space` may enlarge it.
Remaining keywords are passed to `normalform`.
"""
function commutator(a::QExpr,b::QExpr; space=nothing,kwargs...)
    if ismorphism(a) || ismorphism(b)
        normalform_space((a,b),space)
        return normalform(a*b-b*a;space,kwargs...)
    end
    full = normalform_space((a,b),space)
    normalform(a*b-b*a;space=full,kwargs...)
end

"""
    anticommutator(A, B; space=nothing, kwargs...)

Compute the normal form of `A*B + B*A`, using the same space convention as
`commutator`.
"""
function anticommutator(a::QExpr,b::QExpr; space=nothing,kwargs...)
    if ismorphism(a) || ismorphism(b)
        normalform_space((a,b),space)
        return normalform(a*b+b*a;space,kwargs...)
    end
    full = normalform_space((a,b),space)
    normalform(a*b+b*a;space=full,kwargs...)
end

"""
    nested_commutator(X, A, depth; space=nothing, kwargs...)

Compute `ad_X^depth(A)`, with `C₀=A` and `Cₙ₊₁=[X,Cₙ]`. Depth is a nonnegative
integer, not a perturbative order. Depth zero returns the normal form of A in the
shared ambient space. Remaining keywords are passed to `normalform`.
"""
function nested_commutator(x::QExpr,a::QExpr,depth::Integer;space=nothing,kwargs...)
    depth >= 0 || throw(ArgumentError("commutator depth must be nonnegative"))
    if ismorphism(x) || ismorphism(a)
        ismorphism(x) && ismorphism(a) && isendo(x) && x.sig==a.sig || throw(ArgumentError("nested commutators require endomorphisms of one abstract object"))
        normalform_space((x,a),space)
        result=normalform(a;space,kwargs...)
        for _ in 1:depth
            result=commutator(x,result;space,kwargs...)
        end
        return result
    end
    full = normalform_space((x,a),space)
    result = normalform(a;space=full,kwargs...)
    for _ in 1:depth
        result = commutator(x,result;space=full,kwargs...)
        result.op === :zero && break
    end
    result
end
