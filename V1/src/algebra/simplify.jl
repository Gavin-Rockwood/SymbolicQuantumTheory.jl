extended_algebra(spaces,rules)=QAlgebraRules(boundary(spaces),(),Tuple(rules))
extended_algebra(spaces,rules::QAlgebraRules)=QAlgebraRules(boundary(spaces),rules.constructor_rules,rules.simplify_rules)
function scope(x)
    x isa QExpr && ismorphism(x) && return morphism_scope(x)
    found=Set{AbstractSpace}()
    collectscope!(found,x)
    boundary(found)
end
function collectscope!(found,x::QExpr)
    ismorphism(x) && return found # abstract objects are not Hilbert-space supports
    union!(found,x.sig.left); union!(found,x.sig.right)
    for a in x.args; collectscope!(found,a); end
    if x.atom!==nothing && x.atom.kind===:eigenket
        for a in x.atom.data.labels; collectscope!(found,a); end
    end
    found
end
function collectscope!(found,x)
    ux=SymbolicUtils.unwrap(x)
    if ux isa SymbolicUtils.BasicSymbolic
        if SymbolicUtils.isconst(ux)
            v=SymbolicUtils.unwrap_const(ux)
            v===ux || collectscope!(found,v)
        elseif TI.iscall(ux)
            foreach(a -> collectscope!(found,a),TI.arguments(ux))
        end
    elseif ux isa QExpr
        collectscope!(found,ux)
    end
    found
end
# One simultaneous replacement pass. A match returns Some(value), including
# Some(nothing) when that is a valid payload; nothing means no match. Inserted
# values are returned directly, never traversed or matched a second time.
function replace_once(match,x,descend=replacement_children)
    replacement=match(x)
    replacement===nothing ? descend(match,x) : something(replacement)
end
function replacement_children(match,x::QExpr)
    TI.iscall(x) || return x
    args=map(a->a isa QExpr ? replace_once(match,a) : a,x.args)
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
replacement_children(match,x)=x

function qwalk(f,x)
    if x isa QExpr && TI.iscall(x)
        args=map(a -> a isa QExpr ? qwalk(f,a) : a,x.args)
        if !isequal(args,x.args)
            x=TI.maketerm(QExpr,TI.operation(x),args,nothing)
        end
    end
    y=f(x)
    y===nothing ? x : validate_replacement(x,y)
end
mutable struct SimplificationWork
    steps::Int
    max_steps::Int
    max_depth::Int
end
function simplify_tick!(work)
    work.steps+=1
    work.steps<=work.max_steps || throw(ArgumentError("simplify exceeded max_steps"))
end
function simplification_walk(f,x,work,depth=0; preserve_actions=false)
    simplify_tick!(work)
    depth<=work.max_depth || throw(ArgumentError("simplify exceeded max_depth"))
    if x isa QExpr && TI.iscall(x) && !(preserve_actions && x.op === :mul && declared_product(x.args...))
        args=map(a->a isa QExpr ? simplification_walk(f,a,work,depth+1; preserve_actions) : a,x.args)
        isequal(args,x.args) || (x=TI.maketerm(QExpr,TI.operation(x),args,nothing))
    end
    y=f(x)
    y===nothing ? x : validate_replacement(x,y)
end

function product_edge(x::QExpr,left)
    if x.op===:mul
        a,b=x.args
        return left ? (a,b) : (b,a)
    elseif x.op===:power && x.args[2] isa Integer && x.args[2]>1
        base,n=x.args
        return base,base^(n-1)
    end
    x,nothing
end

function factor_edge_identity(factor,left)
    ismorphism(factor) && return identitymap(left ? domain(factor) : codomain(factor))
    identityoperator(left ? factor.sig.right : factor.sig.left)
end

function factor_ordered_sum(x,coefficients,bodies,left)
    edge,rest=product_edge(first(bodies),left)
    (isoperator(edge) || ismorphism(edge)) || return nothing
    remainders=QExpr[first(coefficients)*(rest===nothing ? factor_edge_identity(edge,left) : rest)]
    for (c,body) in zip(Iterators.drop(coefficients,1),Iterators.drop(bodies,1))
        candidate,rest=product_edge(body,left)
        isequal(candidate,edge) || return nothing
        remainder=c*(rest===nothing ? factor_edge_identity(edge,left) : rest)
        isequal(remainder.sig,first(remainders).sig) || return nothing
        push!(remainders,remainder)
    end
    inner=foldl(+,remainders)
    result=left ? edge*inner : inner*edge
    isequal(x.sig,result.sig) ? result : nothing
end

function factor_common_sum(x::QExpr)
    coefficients=map(stored_term_coefficient,x.args)
    bodies=map(proportional_term_body,x.args)
    first_coefficient=first(coefficients)
    if first_coefficient!==IDENTITY && !scalarone(first_coefficient) &&
        all(c->isequal(c,first_coefficient),coefficients) &&
        all(body->isequal(body.sig,first(bodies).sig),bodies)
        return first_coefficient*foldl(+,bodies)
    end
    left=factor_ordered_sum(x,coefficients,bodies,true)
    left===nothing ? factor_ordered_sum(x,coefficients,bodies,false) : left
end

function collect_scalar_sum_terms!(terms,x,c=1)
    if x.op===:scale
        coefficient,body=x.args
        collect_scalar_sum_terms!(terms,body,c*coefficient)
    elseif x.op===:add
        for term in x.args
            collect_scalar_sum_terms!(terms,term,c)
        end
    else
        push!(terms,(c,x))
    end
    terms
end

function collect_additive_like_terms(x)
    any(term->term.op===:scale && term.args[2].op===:add,x.args) || return nothing
    terms=collect_scalar_sum_terms!(Tuple{Number,QExpr}[],x)
    allunique(last.(terms)) && return nothing
    foldl(+,(c*body for (c,body) in terms))
end

"""
    simplify(expr::QExpr; positive=(), simplify_fractions=true,
             extended_algebra=(), strategy=nothing,
             max_passes=100, max_steps=100000, max_depth=256)

Apply local identities and simplify scalar coefficients until the expression
stops changing. This does not generally distribute operator products or expand
powers of sums; use `expand` for ordered polynomial expansion and collection.
An explicitly selected rule may itself introduce a sum. A common scalar
coefficient or an identical ordered operator prefix or suffix can be
factored out of a sum.
Formal bra–ket overlaps distribute sesquilinearly over state sums. This
does not distribute operator actions, products, or powers of sums.

Typed morphisms use an optional context-local `RewriteStrategy`; legacy quantum
spaces use their declared rules and optional `extended_algebra`. Relation rules
match complete existing monomials. Trusted callbacks can match whole sums or
functions as well. No representation or matrix identities are inferred.
Cycles and work limits raise errors. These are oriented rules, not a guarantee
of a shortest expression or a unique canonical result.

Scalar coefficients use exact square-root rules. Assert strict positivity
for this call with `positive=(x,y)`, or use `positive=:all` for all atomic
real scalar symbols. With the default, unspecified signs remain unknown.
Set `simplify_fractions=false` to skip fraction normalization and cancellation
rules. Fraction normalization always protects exact fractional powers.
Scalar inputs use the existing Symbolics methods.
"""
function simplify(x::QExpr;positive=(),simplify_fractions::Bool=true,
        extended_algebra=(),strategy=nothing,max_passes=100,max_steps=100000,max_depth=256)
    all(v->v isa Integer && !(v isa Bool) && 0<v<=typemax(Int),(max_passes,max_steps,max_depth)) ||
        throw(ArgumentError("simplification budgets must be positive integers"))
    if ismorphism(x)
        (extended_algebra isa Tuple && isempty(extended_algebra)) ||
            throw(ArgumentError("typed morphisms use a context-local RewriteStrategy"))
        strategy===nothing || (strategy isa RewriteStrategy ? presentation_check(x,strategy.presentation) :
            throw(ArgumentError("strategy must be a RewriteStrategy")))
        rules=morphism_simplification_rules(strategy)
    else
        strategy===nothing || throw(ArgumentError("RewriteStrategy applies to typed morphisms only"))
        inputscope=scope(x)
        exts=extended_algebra isa QAlgebraRules ? (extended_algebra,) : Tuple(extended_algebra)
        active=filter(a->all(h->h in inputscope,a.required),exts)
        defaults=map(h->default_rules(algebra(h)),inputscope)
        rules=(BUILTIN_SIMPLIFY_RULES..., (r for a in defaults for r in a.simplify_rules)...,
            (r for a in active for r in (a.constructor_rules...,a.simplify_rules...))...)
    end
    work=SimplificationWork(0,Int(max_steps),Int(max_depth))
    assumptions=radical_assumptions(positive)
    radical_rewriter=Ref{Any}(nothing)
    function scalar_simplify(c)
        if !has_scalar_power_rules(c)
            reduced=simplify_scalar_coefficient(c;simplify_fractions)
            (isequal(reduced,c) || !has_scalar_power_rules(reduced)) && return reduced
            c=reduced
        end
        radical_rewriter[]===nothing &&
            (radical_rewriter[]=make_radical_rewriter(assumptions;simplify_fractions))
        Symbolics.simplify(c;rewriter=radical_rewriter[],simplify_fractions=false)
    end
    current=x
    seen=Set{Any}((x,))
    for _ in 1:max_passes
        next=simplification_walk(current,work; preserve_actions=true) do node
            conjugated = conjugated_overlap(node)
            conjugated === nothing || return conjugated
            if node isa QExpr
                reduced=reduce_quantum_scalar_node(node,work)
                reduced===nothing || return reduced
            end
            if node isa QExpr && node.op===:scale
                conjugated_coefficient = conjugated_overlap(node.args[1])
                coefficient = conjugated_coefficient === nothing ? node.args[1] : conjugated_coefficient
                c=scalar_simplify(Symbolics.expand(coefficient))
                isequal(c,node.args[1]) || return c*node.args[2]
            end
            for r in rules
                simplify_tick!(work)
                y=r(node)
                y===nothing || return y
                # Products of identical factors are stored as powers. Keep
                # square-product algebra rules applicable to that notation.
                if node isa QExpr && node.op === :power && node.args[2] >= 2
                    base,n = node.args
                    square = raw(:mul,(base,base),base.sig)
                    reduced = r(square)
                    if reduced !== nothing && !isequal(reduced,square)
                        reduced = validate_replacement(square,reduced)
                        return n == 2 ? reduced : reduced*base^(n-2)
                    end
                end
            end
            node isa QExpr && node.op===:add || return nothing
            collected=collect_additive_like_terms(node)
            collected===nothing ? factor_common_sum(node) : collected
        end
        isequal(next,current) && return next
        next in seen && throw(ArgumentError("simplification rewrite cycle detected"))
        push!(seen,next)
        current=next
    end
    throw(ArgumentError("simplification did not reach a fixed point in $max_passes passes"))
end

structuralkey(x::QExpr)=ismorphism(x) ? repr((x.op,x.atom===nothing ? nothing : x.atom.key,map(a->a isa QExpr ? structuralkey(a) : repr(a),x.args),(mapcontext(x).id,domain(x).key,codomain(x).key))) : repr((x.op,x.atom===nothing ? nothing : x.atom.key,map(a -> a isa QExpr ? structuralkey(a) : repr(a),x.args),map(spacekey,x.sig.left),map(spacekey,x.sig.right)))

function validate_replacement(x,y)
    if x isa QExpr
        if y isa QExpr
            isequal(x.sig,y.sig) || throw(ArgumentError("rule replacement changes signature"))
        elseif y isa Number
            scalarzero(y) && return zerooperator(x.sig)
            isscalar(x) && return y
            isendo(x) && return y*identityoperator(x.sig.left)
            throw(ArgumentError("nonzero scalar rule replacement requires an endomorphism"))
        else
            throw(ArgumentError("rule replacement must be a scalar or QExpr"))
        end
    end
    y
end

