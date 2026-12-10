# Temporary polynomial storage for analytic calculations. Public results remain
# QExpr; words are associative but never commute overlapping generic operators.
mutable struct NormalFormContext
    rules::Tuple
    steps::Int
    max_steps::Int
    max_terms::Int
    max_depth::Int
    cache::Dict{Tuple,Dict{Tuple,Any}}
end

function normalform_step!(ctx, detail)
    ctx.steps += 1
    ctx.steps <= ctx.max_steps || throw(ArgumentError(
        "normalform exceeded max_steps=$(ctx.max_steps) at $detail; check rewrite rules or raise the limit"))
end

function normalform_add!(dest, word, coefficient, ctx)
    value = Symbolics.simplify(get(dest,word,0) + coefficient)
    if scalarzero(value)
        delete!(dest,word)
    else
        dest[word] = value
    end
    length(dest) <= ctx.max_terms || throw(ArgumentError(
        "normalform exceeded max_terms=$(ctx.max_terms); reduce expansion or raise the limit"))
    dest
end

function normalform_multiply(left, right, ctx)
    result = Dict{Tuple,Any}()
    for (a,ca) in left, (b,cb) in right
        normalform_step!(ctx, "product expansion")
        normalform_add!(result,(a...,b...),ca*cb,ctx)
    end
    result
end

function normalform_polynomial(x::QExpr, ctx)
    x.op in (:identity,:globalidentity) && return Dict{Tuple,Any}(()=>1)
    x.op === :zero && return Dict{Tuple,Any}()
    if x.op === :scale
        c,body = x.args
        result = Dict{Tuple,Any}()
        for (word,value) in normalform_polynomial(body,ctx)
            normalform_add!(result,word,c*value,ctx)
        end
        return result
    elseif x.op === :add
        result = Dict{Tuple,Any}()
        for term in x.args, (word,value) in normalform_polynomial(term,ctx)
            normalform_add!(result,word,value,ctx)
        end
        return result
    elseif x.op === :mul && all(isendo,x.args)
        return normalform_multiply(normalform_polynomial(x.args[1],ctx),
            normalform_polynomial(x.args[2],ctx),ctx)
    elseif x.op === :power && x.args[2] >= 0
        base,n = x.args
        polynomial = normalform_polynomial(base,ctx)
        result = Dict{Tuple,Any}(()=>1)
        for _ in 1:n
            result = normalform_multiply(result,polynomial,ctx)
        end
        return result
    end
    # Matrix functions, negative powers and state contractions remain opaque.
    Dict{Tuple,Any}((x,)=>1)
end

function normalform_order(word)
    # Lexicographically smallest ordering subject to every overlapping pair's
    # original order. Adjacent swaps alone are not confluent when an independent
    # factor can move to either side of two noncommuting factors.
    remaining = collect(word)
    ordered = QExpr[]
    while !isempty(remaining)
        candidates = [i for i in eachindex(remaining) if all(j ->
            isempty(intersect(scope(remaining[j]),scope(remaining[i]))),1:i-1)]
        selected = candidates[argmin(map(i -> structuralkey(remaining[i]),candidates))]
        push!(ordered,remaining[selected])
        deleteat!(remaining,selected)
    end
    Tuple(ordered)
end

function normalform_word(word, ctx, active=Set{Tuple}())
    word = normalform_order(word)
    haskey(ctx.cache,word) && return ctx.cache[word]
    word in active && throw(ArgumentError("normalform rewrite cycle at operator word $word"))
    length(active) < ctx.max_depth || throw(ArgumentError(
        "normalform exceeded max_depth=$(ctx.max_depth) at operator word $word; check growing rewrite rules"))
    push!(active,word)
    for i in 1:length(word)-1
        a,b = word[i],word[i+1]
        pair = raw(:mul,(a,b),productsig(a,b))
        for rule in ctx.rules
            normalform_step!(ctx, (rule,pair))
            replacement = rule(pair)
            replacement === nothing && continue
            replacement = validate_replacement(pair,replacement)
            polynomial = normalform_polynomial(replacement,ctx)
            isequal(polynomial,Dict{Tuple,Any}((a,b)=>1)) && continue
            result = Dict{Tuple,Any}()
            for (middle,c) in polynomial
                next = (word[1:i-1]...,middle...,word[i+2:end]...)
                for (reduced,d) in normalform_word(next,ctx,active)
                    normalform_add!(result,reduced,c*d,ctx)
                end
            end
            delete!(active,word)
            ctx.cache[word] = result
            return result
        end
    end
    delete!(active,word)
    result = Dict{Tuple,Any}(word=>1)
    ctx.cache[word] = result
    result
end

function normalform_space(values, space)
    if any(v->v isa QExpr && ismorphism(v),values)
        all(v->v isa QExpr && ismorphism(v) && isendo(v),values) || throw(ArgumentError("typed operator calculus requires endomorphisms of one object"))
        obj=domain(first(values))
        all(v->domain(v)==obj,values) || throw(ArgumentError("typed maps have different ambient objects; supply explicit identifications"))
        full=space===nothing ? obj : space
        full isa Union{MapObject,StateSpaceModel} && ambient_signature(full)==MorphismSignature(obj,obj) || throw(ArgumentError("typed ambient model/object must match exactly; no implicit embedding or transport"))
        return full
    end
    represented = Set{AbstractSpace}()
    for value in values
        value isa QExpr || throw(ArgumentError("expected a quantum operator"))
        ismorphism(value) && throw(ArgumentError("this operation requires a represented Hilbert-space operator, not an abstract morphism"))
        isendo(value) || throw(ArgumentError("analytic operator operations require endomorphisms"))
        union!(represented,value.sig.left)
    end
    full = space === nothing ? boundary(represented) : boundary(space)
    issubset(represented,Set(full)) || throw(ArgumentError("space must contain every operator's support"))
    full
end

"""
    normalform(A; space=nothing, extended_algebra=(), max_steps=100000, max_terms=10000, max_depth=256)

Expand an endomorphism polynomial into associative ordered words, apply declared
adjacent-product rules, and collect coefficients. Repeated factors return as
powers. Independent spaces commute; overlapping generic operators do not.
`space` optionally embeds the result into a larger ambient space. Identities and
zeros retain that space. Explicit `occupation_function` nodes activate a
bosonic multimode ladder/function normal form, including rational coefficient
cancellation and shifts. Other negative powers, matrix functions and state
contractions are opaque factors. This is an explicit analytic operation: ordinary construction
and structural equality remain unchanged. Arbitrary custom rules need not admit
a unique normal form; cycles and expansion limits raise errors.
"""
function normalform(x::QExpr; space=nothing, extended_algebra=(), max_steps=100000, max_terms=10000, max_depth=256, strategy=nothing)
    if ismorphism(x)
        extended_algebra isa Tuple && isempty(extended_algebra) || throw(ArgumentError("typed maps use context-local RewriteStrategy, not legacy algebra extensions"))
        if space!==nothing
            normalform_space((x,),space)
            if space isa StateSpaceModel
                strategy===nothing || throw(ArgumentError("choose finite realization or abstract rewrite strategy explicitly"))
                return realized_normalform(x,space;max_steps,max_terms,max_depth)
            end
        end
        return morphism_normalform(x;strategy,max_steps,max_terms,max_depth)
    end
    strategy===nothing || throw(ArgumentError("RewriteStrategy applies to abstract morphisms only"))
    full = normalform_space((x,),space)
    max_steps isa Integer && max_steps > 0 || throw(ArgumentError("max_steps must be positive"))
    max_terms isa Integer && max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    max_depth isa Integer && max_depth > 0 || throw(ArgumentError("max_depth must be positive"))
    occupations=occupation_nodes(x)
    if !isempty(occupations)
        occupations=sort!(occupation_generators(x);by=structuralkey)
        numbers=length(occupations)==1 ? only(occupations) : Tuple(occupations)
        spins=transition_spin_nodes(full)
        (extended_algebra isa Tuple && isempty(extended_algebra)) || throw(ArgumentError("occupation normalization does not accept custom rewrite rules"))
        isempty(spins) || return transition_normalform(x,Tuple(occupations),spins,full;max_steps,max_terms,max_depth)
        return occupation_normalform(x,numbers,full;max_steps,max_terms,max_depth)
    end
    required = boundary(union(Set(scope(x)),Set(full)))
    exts = extended_algebra isa QAlgebraRules ? (extended_algebra,) : Tuple(extended_algebra)
    active = filter(a -> all(h -> h in required,a.required),exts)
    defaults = map(h -> default_rules(algebra(h)),required)
    rules = (BUILTIN_SIMPLIFY_RULES...,
        (r for a in defaults for r in (a.constructor_rules...,a.simplify_rules...))...,
        (r for a in active for r in (a.constructor_rules...,a.simplify_rules...))...)
    ctx = NormalFormContext(rules,0,max_steps,max_terms,max_depth,Dict{Tuple,Dict{Tuple,Any}}())
    polynomial = Dict{Tuple,Any}()
    for (word,c) in normalform_polynomial(x,ctx)
        for (reduced,d) in normalform_word(word,ctx)
            normalform_add!(polynomial,reduced,c*d,ctx)
        end
    end
    result = zerooperator(full)
    for word in sort!(collect(keys(polynomial));by=w -> map(structuralkey,w))
        term = isempty(word) ? identityoperator(full) : foldl(*,word)
        missing = setdiff(full,term.sig.left)
        isempty(missing) || (term = term*identityoperator(missing))
        result += polynomial[word]*term
    end
    result
end
