"""
    commutator(A, B; space=nothing, kwargs...)

Compute the normal form of `A*B - B*A`. Both operands must be endomorphisms.
The default ambient space is the union of their supports; `space` may enlarge it.
Remaining keywords are passed to `normalform`.
"""
function commutator(a::QExpr,b::QExpr; space=nothing,kwargs...)
    full = normalform_space((a,b),space)
    normalform(a*b-b*a;space=full,kwargs...)
end

"""
    anticommutator(A, B; space=nothing, kwargs...)

Compute the normal form of `A*B + B*A`, using the same space convention as
`commutator`.
"""
function anticommutator(a::QExpr,b::QExpr; space=nothing,kwargs...)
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
    full = normalform_space((x,a),space)
    result = normalform(a;space=full,kwargs...)
    for _ in 1:depth
        result = commutator(x,result;space=full,kwargs...)
        result.op === :zero && break
    end
    result
end
