"""
    DiracDelta(x; measure=ContinuousMeasure(:dx), order=0)

Construct a formal Dirac delta of a real scalar argument. The measure is
part of the symbolic expression. `order` is the nonnegative order of the
distributional derivative with respect to its argument. No pointwise value
is assigned, including at zero.
"""
DiracDelta(x::Real;measure::ContinuousMeasure=ContinuousMeasure(:dx),order::Integer=0) =
    DiracDelta(x,measure,order)

function DiracDelta(x::Real,measure::ContinuousMeasure,order::Integer)
    !(order isa Bool) && 0<=order<=typemax(Int) || throw(ArgumentError("Dirac delta order must be a nonnegative integer"))
    scalarcall(DiracDelta,x,measure,Int(order);real=true)
end

"""
    KroneckerDelta(a, b; measure=CountingMeasure(()))

Return `1` for equal labels and `0` for known unequal numeric labels.
Otherwise keep a formal two-argument Kronecker delta. Counting `Index`
arguments supply their measure when none is given and must agree with it.
"""
function KroneckerDelta(a,b;measure::CountingMeasure=kronecker_measure(a,b))
    for i in (a,b)
        i isa Index && !isequal(i.measure,measure) && throw(ArgumentError("Kronecker delta indices must use the same counting measure"))
    end
    a isa Index && (a=indexvalue(a))
    b isa Index && (b=indexvalue(b))
    KroneckerDelta(a,b,measure)
end

function kronecker_measure(a,b)
    i=a isa Index ? a : b isa Index ? b : nothing
    i===nothing && return CountingMeasure(())
    i.measure isa CountingMeasure || throw(ArgumentError("Kronecker delta requires a counting measure"))
    i.measure
end

concrete_delta_label(x) = x isa Number
concrete_delta_label(x::Symbolics.Num) = Symbolics.value(x) isa Number
concrete_delta_label(x::Complex{<:Symbolics.Num}) = concrete_delta_label(real(x)) && concrete_delta_label(imag(x))
function KroneckerDelta(a,b,measure::CountingMeasure)
    isequal(a,b) && return 1
    concrete_delta_label(a) && concrete_delta_label(b) && return 0
    scalarcall(KroneckerDelta,a,b,measure;real=true)
end

# An extension measure or a non-scalar coordinate pair need not define
# subtraction. Retain its previous opaque pair representation.
formal_delta_pair(measure,a,b) = scalarcall(formal_delta_pair,measure,a,b;real=true)

const DeltaOperation = Union{typeof(DiracDelta),typeof(KroneckerDelta),typeof(formal_delta_pair)}
SymbolicUtils.promote_symtype(::DeltaOperation,args::Type...) = Real
SymbolicUtils.promote_shape(::DeltaOperation,args::SymbolicUtils.ShapeT...) = SymbolicUtils.ShapeVecT()

rebuild_custom_scalar(f::DeltaOperation,args) = f(args...)

Symbolics.@register_derivative DiracDelta(x,measure,order) 1 begin
    m=SymbolicUtils.unwrap_const(measure)
    n=SymbolicUtils.unwrap_const(order)
    Symbolics.unwrap(DiracDelta(Symbolics.wrap(x),m,big(n)+1))
end

function math_delta(::typeof(DiracDelta),values,latex,leaf,fence)
    x,_,order=values
    suffix = order==0 ? "" : order==1 ? "'" : latex ? "^{("*string(order)*")}" : "^("*string(order)*")"
    (latex ? "\\delta" : "δ") * suffix * fence(x)
end
function math_delta(::typeof(KroneckerDelta),values,latex,leaf,fence)
    a,b,_=values
    latex ? "\\delta_{" * leaf(a) * "," * leaf(b) * "}" : "δ[" * leaf(a) * ", " * leaf(b) * "]"
end
function math_delta(::typeof(formal_delta_pair),values,latex,leaf,fence)
    _,a,b=values
    (latex ? "\\delta" : "δ") * math_fence(leaf(a) * " - " * leaf(b),latex)
end
