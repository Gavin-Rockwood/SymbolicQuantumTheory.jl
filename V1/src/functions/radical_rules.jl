function real_scalar_atom(x)
    x isa SymbolicUtils.BasicSymbolic && !TI.iscall(x) &&
        !SymbolicUtils.isconst(x) && SymbolicUtils.symtype(x)<:Real &&
        SymbolicUtils.symtype(x)!==Bool
end

function radical_assumptions(positive)
    positive===:all && return :all
    positive isa Tuple || throw(ArgumentError("positive must be a tuple of real scalar symbols or :all"))
    atoms=map(SymbolicUtils.unwrap,positive)
    all(real_scalar_atom,atoms) || throw(ArgumentError("positive assumptions require atomic real scalar symbols"))
    atoms
end

scalar_product_factors(x)=TI.iscall(x) && TI.operation(x)===(*) ? TI.arguments(x) : (x,)

function scalar_power_parts(x)
    if TI.iscall(x)
        TI.operation(x)===(^) && return (TI.arguments(x)...,true)
        TI.operation(x)===sqrt && return (only(TI.arguments(x)),1//2,true)
    end
    (x,1,false)
end

function same_base_power(a,b)
    x,_,apower=scalar_power_parts(a)
    y,_,bpower=scalar_power_parts(b)
    (apower || bpower) && isequal(x,y)
end

function has_cancellable_power(n,d)
    bottom=scalar_product_factors(d)
    summands=TI.iscall(n) && TI.operation(n)===(+) ? TI.arguments(n) : (n,)
    any(t->any(a->any(b->same_base_power(a,b),bottom),scalar_product_factors(t)),summands)
end

function grouped_scalar_exponent(factors,used,base)
    exponent=0
    for (i,factor) in enumerate(factors)
        used[i] && continue
        candidate,power,_=scalar_power_parts(factor)
        if isequal(candidate,base)
            used[i]=true
            exponent+=power
        end
    end
    exponent
end

function cancel_scalar_powers(numerator,denom)
    top=scalar_product_factors(numerator)
    bottom=scalar_product_factors(denom)
    usedtop=falses(length(top))
    usedbottom=falses(length(bottom))
    factors=Any[]
    for (i,a) in enumerate(top)
        usedtop[i] && continue
        base,_,_=scalar_power_parts(a)
        if any(j->!usedbottom[j] && isequal(base,first(scalar_power_parts(bottom[j]))),eachindex(bottom))
            m=grouped_scalar_exponent(top,usedtop,base)
            n=grouped_scalar_exponent(bottom,usedbottom,base)
            power=SymbolicUtils.unwrap_const(simplify_scalar_coefficient(m-n))
            # A held rational power avoids eager numeric factoring of its base.
            value=power isa Rational && denominator(power)!=1 ?
                SymbolicUtils.term(^,base,power) : base^power
            push!(factors,value)
        else
            push!(factors,a)
            usedtop[i]=true
        end
    end
    any(usedbottom) || return nothing
    num=foldl(*,factors;init=1)
    den=foldl(*,(x for (i,x) in enumerate(bottom) if !usedbottom[i]);init=1)
    scalarone(SymbolicUtils.unwrap_const(den)) && return num
    num isa Integer && den isa Integer ? num//den : num/den
end

function has_scalar_power_rules(x)
    x isa Complex && return has_scalar_power_rules(real(x)) || has_scalar_power_rules(imag(x))
    node=SymbolicUtils.unwrap(x)
    node isa SymbolicUtils.BasicSymbolic && TI.iscall(node) || return false
    head=TI.operation(node)
    args=TI.arguments(node)
    head in (sqrt,abs) && return true
    head===(/) && has_cancellable_power(args...) && return true
    any(has_scalar_power_rules,args)
end

function split_cancellable_quotient(x)
    TI.iscall(x) && TI.operation(x)===(/) || return nothing
    n,d=TI.arguments(x)
    TI.iscall(n) && TI.operation(n)===(+) || return nothing
    summands=TI.arguments(n)
    reduced=map(t->cancel_scalar_powers(t,d),summands)
    all(isnothing,reduced) && return nothing
    sum(r===nothing ? t/d : r for (t,r) in zip(summands,reduced))
end

function distribute_exact_denominator(x)
    TI.iscall(x) && TI.operation(x)===(/) || return x
    n,d=TI.arguments(x)
    divisor=SymbolicUtils.unwrap_const(d)
    divisor isa Union{Integer,Rational} && !iszero(divisor) &&
        TI.iscall(n) && TI.operation(n)===(+) || return x
    invdiv=divisor isa Integer ? 1//divisor : inv(divisor)
    sum(a->invdiv*a,TI.arguments(n))
end

# Extract perfect squares without an unbounded integer factorization.
function square_parts(n::Integer)
    outside=one(n)
    for divisor in 2:97
        root=isqrt(n)
        root*root==n && return outside*root,one(n)
        square=divisor^2
        square>n && break
        while iszero(rem(n,square))
            n=div(n,square)
            outside*=divisor
        end
    end
    outside,n
end

function extract_numeric_square(radicand)
    factors=scalar_product_factors(radicand)
    index=findfirst(factors) do f
        c=SymbolicUtils.unwrap_const(f)
        c isa Union{Integer,Rational} && c>0 && c!=1
    end
    index===nothing && return nothing
    c=SymbolicUtils.unwrap_const(factors[index])
    outside_n,inside_n=square_parts(numerator(c))
    outside_d,inside_d=square_parts(denominator(c))
    outside_n==outside_d && return nothing
    outside=outside_n//outside_d
    inside=inside_n//inside_d
    for (i,f) in enumerate(factors)
        i==index || (inside*=f)
    end
    scalarone(SymbolicUtils.unwrap_const(inside)) && return outside
    outside*SymbolicUtils.term(sqrt,inside)
end

"""
    radical_rules(; positive=())

Build an exact scalar rewriter for `Symbolics.simplify`. Pass
`simplify_fractions=false` to that call so it does not run a separate fraction
pass after the rewriter. The rewriter composes ordinary scalar simplification
with exact numeric square-factor extraction, selected square-root identities,
and cancellation of powers with the same
base, where the denominator is nonzero.

Use `positive=(x,y)` to assert strict positivity for real scalar symbols in
this call, or `positive=:all` to assert it for every atomic real scalar
symbol visited by the rewriter. The default leaves unknown signs unknown.
"""
radical_rules(;positive=())=make_radical_rewriter(radical_assumptions(positive))

function make_radical_rewriter(positive; simplify_fractions::Bool=true)
    assumed(x)=real_scalar_atom(x) && (positive===:all || any(p->isequal(x,p),positive))
    function known_positive(x)
        a=SymbolicUtils.unwrap_const(x)
        a isa Real && return isfinite(a) && a>0
        assumed(a) && return true
        TI.iscall(a) || return false
        TI.operation(a) in ((+),(*),(/)) && all(known_positive,TI.arguments(a))
    end
    function odd_power(x)
        n=SymbolicUtils.unwrap_const(x)
        n isa Integer && n>1 && isodd(n)
    end
    positive_symbolic(x)=x isa SymbolicUtils.BasicSymbolic &&
        !SymbolicUtils.isconst(x) && known_positive(x)
    function absorb_denominator(p,a)
        TI.iscall(a) && TI.operation(a)===(/) || return nothing
        n,d=TI.arguments(a)
        isequal(p,d) ? sqrt(p*n) : nothing
    end
    odd=SymbolicUtils.@rule sqrt(~a)^(~p::odd_power) => (~a)^((SymbolicUtils.unwrap_const(~p)-1)÷2)*sqrt(~a)
    ratio=SymbolicUtils.@rule ~n/sqrt(~a::positive_symbolic) => (~n*sqrt(~a))/~a
    absorb=SymbolicUtils.@acrule ~p::assumed*sqrt(~a::known_positive) => absorb_denominator(~p,~a)
    absolute=SymbolicUtils.@rule abs(~x::assumed) => ~x
    numeric_square=SymbolicUtils.@rule sqrt(~x) => extract_numeric_square(~x)
    cancel=SymbolicUtils.@rule ~a/~b => cancel_scalar_powers(~a,~b)
    R=SymbolicUtils.Rewriters
    rules=simplify_fractions ? (cancel,numeric_square,odd,ratio,absorb,absolute) :
        (numeric_square,odd,absorb,absolute)
    walk=R.Postwalk(R.PassThrough(R.Chain(rules)))
    split=R.Postwalk(R.PassThrough(split_cancellable_quotient))
    finish(value)=simplify_fractions ? split(distribute_exact_denominator(value)) : value
    function rewrite_radicals(x)
        normalized=simplify_scalar_coefficient(x;simplify_fractions)
        has_scalar_power_rules(normalized) || return normalized
        # Keep a recognizable symbolic quotient available to the rules even
        # when the ordinary scalar pass has already regrouped its factors.
        value=walk(x)
        if isequal(value,x)
            isequal(normalized,x) && return finish(normalized)
            value=walk(normalized)
            isequal(value,normalized) && return finish(normalized)
        end
        reduced=SymbolicUtils.simplify(value;expand=true,
            simplify_fractions=simplify_fractions && !contains_fractional_rational_power(value))
        finish(reduced)
    end
end
