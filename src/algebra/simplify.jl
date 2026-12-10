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
function simplify(x;extended_algebra=())
    if x isa QExpr && ismorphism(x)
        (extended_algebra isa Tuple && isempty(extended_algebra)) || throw(ArgumentError("use an explicit RewriteStrategy with normalform for morphisms"))
        return morphism_normalform(x)
    end
    inputscope=scope(x)
    exts=extended_algebra isa QAlgebraRules ? (extended_algebra,) : Tuple(extended_algebra)
    active=filter(a -> all(h -> h in inputscope,a.required),exts)
    defaults=map(h->default_rules(algebra(h)),inputscope)
    rules=(BUILTIN_SIMPLIFY_RULES..., (r for a in defaults for r in a.simplify_rules)..., (r for a in active for r in (a.constructor_rules...,a.simplify_rules...))...)
    current=x
    # Trusted oriented rules; bounded iteration prevents accidental user-rule loops.
    for _ in 1:100
        next=qwalk(current) do node
            conjugated = conjugated_overlap(node)
            conjugated === nothing || return conjugated
            if node isa QExpr && node.op===:scale
                conjugated_coefficient = conjugated_overlap(node.args[1])
                coefficient = conjugated_coefficient === nothing ? node.args[1] : conjugated_coefficient
                c=Symbolics.simplify(Symbolics.expand(coefficient))
                isequal(c,node.args[1]) || return c*node.args[2]
            end
            if node isa QExpr && node.op===:scale && node.args[2].op===:add
                return foldl(+,(node.args[1]*t for t in node.args[2].args))
            end
            for r in rules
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
            nothing
        end
        isequal(next,current) && return next
        current=next
    end
    throw(ArgumentError("simplification did not reach a fixed point in 100 passes"))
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

