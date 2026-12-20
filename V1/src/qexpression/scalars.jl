function scalarcall(f,args...;real=false)
    Symbolics.wrap(SymbolicUtils.term(f,args...;type=real ? Real : Complex{Real},shape=SymbolicUtils.ShapeVecT()))
end

# Symbolics keeps radicals exact, including for concrete integer labels.
function exactroot(v)
    if v isa Integer && v>=0
        r=isqrt(v)
        r*r==v && return r
    end
    sqrt(Symbolics.Num(v))
end
const SQRT_TWO = exactroot(2)

struct ReducedPlanckDisplay end
const hbar = Symbolics.wrap(SymbolicUtils.setmetadata(
    Symbolics.unwrap(Symbolics.variable(:hbar; T=Real)), ReducedPlanckDisplay, true))

# Symbolic scalar sums sort Const-wrapped quantum operands. Supply an internal
# structural order without claiming that quantum expressions have numerical <.
SymbolicUtils.:<ₑ(a::QExpr, b::QExpr) = structuralkey(a) < structuralkey(b)
