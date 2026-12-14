# SymbolicUtils' fraction pass distributes (num/den)^r and evaluates literal
# factors numerically for fractional r. Leave such powers intact in coefficient
# normalization. The other simplify passes still handle exact equal factors.
function contains_fractional_rational_power(x)
    x isa Complex && return contains_fractional_rational_power(real(x)) ||
        contains_fractional_rational_power(imag(x))
    node=SymbolicUtils.unwrap(x)
    node isa SymbolicUtils.BasicSymbolic && TI.iscall(node) || return false
    args=TI.arguments(node)
    if TI.operation(node)===(^)
        exponent=SymbolicUtils.unwrap_const(args[2])
        exponent isa Rational && denominator(exponent)!=1 && return true
    end
    any(contains_fractional_rational_power,args)
end

simplify_scalar_coefficient(x; simplify_fractions::Bool=true)=Symbolics.simplify(x;
    simplify_fractions=simplify_fractions && !contains_fractional_rational_power(x))

# Rational coefficient normalization is important for verifying energy-denominator
# equations. Quantum ordering remains the responsibility of expand.
function rational_scalar(x)
    x isa Complex && return rational_scalar(real(x))+im*rational_scalar(imag(x))
    expanded=Symbolics.expand(x)
    contains_fractional_rational_power(expanded) &&
        return Symbolics.simplify(expanded;simplify_fractions=false)
    Symbolics.simplify(Symbolics.simplify_fractions(expanded))
end
rational_scalar_zero(x) = scalarzero(rational_scalar(x))

function scalar_expression_finite(x)
    x isa Complex && return scalar_expression_finite(real(x)) && scalar_expression_finite(imag(x))
    u=SymbolicUtils.unwrap(x)
    if u isa SymbolicUtils.BasicSymbolic
        SymbolicUtils.isconst(u) && return scalar_expression_finite(SymbolicUtils.unwrap_const(u))
        return !TI.iscall(u) || all(scalar_expression_finite,TI.arguments(u))
    end
    !(u isa Number) || isfinite(u)
end
