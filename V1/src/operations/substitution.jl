"""
    substitute(expr, replacements::AbstractDict)

Replace original nodes once, then rebuild their enclosing operations through
constructors. A whole-node match takes precedence over child matches; inserted
replacements are not traversed. No extra simplification, expansion, or factoring
pass runs. Bound indices retain capture avoidance, and typed morphisms retain
endpoint and central-scalar checks.
"""
function substitute(x,replacements::AbstractDict)
    match(node)=if haskey(replacements,node)
        Some(check_substitution(node,replacements[node]))
    else
        nothing
    end
    replace_once(match,x,(_,node)->substitute_children(node,replacements))
end

function check_substitution(node,value)
    if node isa QExpr && ismorphism(node)
        value isa QExpr && ismorphism(value) && value.sig==node.sig ||
            throw(ArgumentError("morphism substitution must preserve endpoints and context"))
    end
    value
end

# An exact local transform reuses the substitution descent, but computes its
# replacement only at a match. Surrounding binders remain in force.
abstract type LocalSubstitution end

struct SelectedSubstitution{T,F,C,I} <: LocalSubstitution
    target::T
    transform::F
    cached::C
    binders::I
end

function substitute_selected(transform,x,target)
    selection=SelectedSubstitution(target,transform,Ref{Any}(nothing),())
    result=substitute(x,selection)
    selection.cached[]===nothing ? x : result
end

function substitute(x,s::SelectedSubstitution)
    match(node)=if isequal(node,s.target)
        if s.cached[]===nothing
            result=check_substitution(node,s.transform(s.target))
            if node isa QExpr
                result isa QExpr && signature(result)==signature(node) ||
                    throw(ArgumentError("selected expansion must preserve the target signature"))
            else
                result isa Number || throw(ArgumentError("selected scalar expansion must remain scalar"))
            end
            s.cached[]=Some(result)
        end
        result=something(s.cached[])
        any(i->contains_index(result,i) && !contains_index(node,i),s.binders) &&
            throw(ArgumentError("selected expansion would capture a new bound index"))
        Some(result)
    else
        nothing
    end
    replace_once(match,x,(_,node)->substitute_children(node,s))
end

function scoped_substitution(s::SelectedSubstitution,indices)
    any(i->isequal(s.target,i) || isequal(s.target,indexvalue(i)),indices) && return nothing
    SelectedSubstitution(s.target,s.transform,s.cached,(s.binders...,indices...))
end

struct ZeroSubstitution{T,O} <: LocalSubstitution
    targets::T
    order::O
end

"""
    set_zero(expr, targets...; order=nothing)

Set exact occurrences of `targets` to zero. With a positive integer `order`,
zero direct integer powers of each target at or above that exponent. A bare
target counts as order one. Smaller powers, negative powers and fractional
powers of a target are kept in cutoff mode.

Matches use the original expression tree and preserve quantum signatures.
This operation rebuilds through ordinary constructors without expansion or
factor counting. In particular, an ordered product such as `a*b*a` is not
a power of `a`.
"""
function set_zero(x,targets...;order=nothing)
    x isa Union{Number,QExpr,SymbolicUtils.BasicSymbolic} ||
        throw(ArgumentError("set_zero expects a scalar or QExpr"))
    !isempty(targets) && all(t->t isa Union{Number,QExpr,SymbolicUtils.BasicSymbolic},targets) ||
        throw(ArgumentError("set_zero needs at least one scalar or QExpr target"))
    order===nothing || (order isa Integer && !(order isa Bool) && order>0) ||
        throw(ArgumentError("set_zero order must be a positive integer"))
    substitute(x,ZeroSubstitution(targets,order))
end

zero_target(s::ZeroSubstitution,node)=any(t->isequal(t,node),s.targets)
matched_zero(node)=node isa QExpr ? zerooperator(signature(node)) : 0

function zero_direct_power(node)
    if node isa QExpr
        return node.op===:power ? node.args : nothing
    end
    tree=SymbolicUtils.unwrap(node)
    tree isa SymbolicUtils.BasicSymbolic && TI.iscall(tree) && TI.operation(tree)===(^) || return nothing
    base,power=TI.arguments(tree)
    (base,SymbolicUtils.isconst(power) ? SymbolicUtils.unwrap_const(power) : power)
end

function zero_match(node,s::ZeroSubstitution)
    (s.order===nothing || s.order==1) && zero_target(s,node) && return Some(matched_zero(node))
    s.order===nothing && return nothing
    power=zero_direct_power(node)
    if power!==nothing && zero_target(s,first(power))
        exponent=last(power)
        # Protect the base from a second match when the exponent is below the cutoff.
        return Some(exponent isa Integer && exponent>=s.order ? matched_zero(node) : node)
    end
    nothing
end

substitute(x,s::ZeroSubstitution)=replace_once(node->zero_match(node,s),x,
    (_,node)->substitute_children(node,s))

scoped_substitution(s::ZeroSubstitution,indices)=
    substitution_excluding(s,(indices...,map(indexvalue,indices)...))

substitution_unchanged(replacements,old,new)=false
substitution_unchanged(::LocalSubstitution,old,new)=isequal(old,new)
substitution_index(x,replacements)=get(replacements,indexvalue(x),x)
substitution_index(x,::LocalSubstitution)=x
substitution_leaf(x,replacements)=Symbolics.substitute(x,replacements)
substitution_leaf(x,::LocalSubstitution)=x
substitution_excluding(replacements,coordinates)=Dict(k=>v for (k,v) in replacements if !any(c->isequal(k,c),coordinates))
substitution_excluding(s::SelectedSubstitution,coordinates)=any(c->isequal(s.target,c),coordinates) ? nothing : s
function substitution_excluding(s::ZeroSubstitution,coordinates)
    targets=filter(t->!any(c->isequal(t,c),coordinates),s.targets)
    isempty(targets) ? nothing : ZeroSubstitution(targets,s.order)
end

substitute_scalar_arguments(head,args,replacements)=map(a->substitute(a,replacements),args)
function substitute_scalar_arguments(head,args,s::ZeroSubstitution)
    if s.order!==nothing && head===(/)
        numerator,denominator=args
        power=zero_direct_power(denominator)
        if zero_target(s,denominator) || (power!==nothing && zero_target(s,first(power)))
            # Symbolics can store a negative power in a quotient. Preserve
            # that denominator but still apply the cutoff to the numerator.
            return [substitute(numerator,s),denominator]
        end
    end
    map(a->substitute(a,s),args)
end

function substitute_children(x::QExpr,replacements)
    ismorphism(x) && return morphism_substitute(x,replacements)
    if x.atom!==nothing && x.atom.kind===:generator
        d=x.atom.data
        label=substitute(d.label,replacements)
        return substitution_unchanged(replacements,d.label,label) ? x : generator(d.space,x.atom.name;label)
    end
    if x.atom!==nothing && x.atom.kind===:eigenket
        d=x.atom.data
        ls=map(v -> substitute(v,replacements),d.labels)
        degeneracy=substitute(d.degeneracy,replacements)
        substitution_unchanged(replacements,(d.labels,d.degeneracy),(ls,degeneracy)) && return x
        return ket(d.family,ls...;degeneracy,normalized=d.normalized)
    end
    x.op in (:bound,:resolution) && return substitute_bound(x,replacements)
    if x.op===:occupation
        local_replacements=substitution_excluding(replacements,occupation_coordinates(occupation_tuple(x.args[1])))
        local_replacements===nothing && return x
        ns=x.args[1] isa Tuple ? map(n->substitute(n,local_replacements),x.args[1]) : substitute(x.args[1],local_replacements)
        body=substitute(x.args[2],local_replacements)
        substitution_unchanged(replacements,x.args,(ns,body)) && return x
        return rebuild_occupation(ns,body)
    end
    isempty(x.args) && return x
    args=map(a->substitute(a,replacements),x.args)
    substitution_unchanged(replacements,x.args,args) && return x
    TI.maketerm(QExpr,TI.operation(x),args,nothing)
end
function substitute_children(x,replacements)
    x isa Index && return substitution_index(x,replacements)
    if x isa Complex
        u=SymbolicUtils.unwrap(x)
        is_overlap_call(u) && return substitute(u,replacements)
        old=(real(x),imag(x)); parts=map(v->substitute(v,replacements),old)
        return substitution_unchanged(replacements,old,parts) ? x : complex(parts...)
    end
    ux=SymbolicUtils.unwrap(x)
    if ux isa SymbolicUtils.BasicSymbolic
        if SymbolicUtils.isconst(ux)
            v=SymbolicUtils.unwrap_const(ux)
            result=substitute(v,replacements)
            return substitution_unchanged(replacements,v,result) ? x : result
        elseif TI.iscall(ux)
            if TI.operation(ux)===qchartintegral
                spec,density,body=map(SymbolicUtils.unwrap_const,TI.arguments(ux))
                return replace_chart_integral(spec,density,body,replacements)
            end
            if TI.operation(ux)===qbound
                idx,m,body=map(SymbolicUtils.unwrap_const,TI.arguments(ux))
                return substitute_scalar_bound(x,idx,m,body,replacements)
            end
            original=TI.arguments(ux)
            args=substitute_scalar_arguments(TI.operation(ux),original,replacements)
            substitution_unchanged(replacements,original,args) && return x
            if TI.operation(ux) in (real,imag) && only(args) isa Complex
                return TI.operation(ux)(only(args))
            end
            rebuilt_custom=rebuild_custom_scalar(TI.operation(ux),args)
            rebuilt_custom===nothing || return rebuilt_custom
            if TI.operation(ux)===qfactorial && only(args) isa Number && !(only(args) isa Symbolics.Num)
                return qfactorial(only(args))
            end
            rebuilt=TI.maketerm(typeof(ux),TI.operation(ux),args,TI.metadata(ux))
            return Symbolics.wrap(rebuilt)
        end
        return substitution_leaf(x,replacements)
    end
    x
end

substitute_scalar_bound(x,idx,m,body,replacements)=scalar_substitute_bound(idx,m,body,replacements)
function substitute_scalar_bound(x,idx,m,body,s::LocalSubstitution)
    local_plan=scoped_substitution(s,(idx,))
    local_plan===nothing && return x
    result=substitute(body,local_plan)
    isequal(result,body) ? x : rebuild_bound(idx,m,result)
end

function substitute_bound(x::QExpr,s::LocalSubstitution)
    idx,m,body=x.args[1:3]
    local_plan=scoped_substitution(s,(idx,))
    local_plan===nothing && return x
    result=substitute(body,local_plan)
    isequal(result,body) && return x
    x.op===:resolution ? rebuild_resolution(idx,m,result,x.args[4]) : rebuild_bound(idx,m,result)
end

function replace_chart_integral(spec,density,body,s::LocalSubstitution)
    local_plan=scoped_substitution(s,spec.indices)
    d=Symbolics.wrap(density); b=Symbolics.wrap(body)
    local_plan===nothing && return rebuild_chart_integral(spec,d,b)
    rebuild_chart_integral(spec,substitute(d,local_plan),substitute(b,local_plan))
end
