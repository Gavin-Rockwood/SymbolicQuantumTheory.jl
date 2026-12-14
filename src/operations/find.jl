"""
    @pattern expression

Build a SymbolicUtils search rule for use with `find`. A bare `*` or
`_` matches one argument, `~name` binds a named argument, and `~~name`
matches a sequence of arguments at that call. Ordinary identifiers denote
their caller-scope values. Product patterns on operators preserve order and
grouping.

```julia
find(H, @pattern(cos(*)))
find(H, @pattern(cos(X * _)))
```
"""
macro pattern(expression)
    lhs=search_pattern_wildcards(expression)
    esc(Expr(:macrocall,GlobalRef(SymbolicUtils,Symbol("@rule")),__source__,
        Expr(:call,:(=>),lhs,true)))
end

function search_pattern_wildcards(expression)
    if expression in (:*, :_)
        return Expr(:call,:~,gensym(:wildcard))
    elseif expression isa Expr && expression.head===:call
        # Only arguments are patterns. The call head can itself be `*`.
        return Expr(:call,first(expression.args),map(search_pattern_wildcards,expression.args[2:end])...)
    end
    expression
end

const SearchExpression=Union{QExpr,Number,SymbolicUtils.BasicSymbolic}

abstract type SearchPattern end
struct SearchWildcard <: SearchPattern end
struct SearchCall{F,A<:Tuple} <: SearchPattern
    head::F
    arguments::A
end

"""
    @...

Match one subtree in an expression search. Supported calls build patterns
when an operand contains a wildcard. For example, `find(H, cos(X * @...))`
matches a cosine of a product with literal left operand `X`.

Build patterns with binary `+`, `*`, `^`, and `tensor`, or unary
`exp`, `sin`, `cos`, and `adjoint`. Every wildcard matches independently.
Use `@pattern` for other call heads or an argument sequence (`~~rest`).
"""
macro var"..."()
    :(SearchWildcard())
end

# Only operations with a pattern operand take these paths. Keep call and
# operand order exactly as supplied, including nested binary groupings.
for head in (:+,:*,:^)
    @eval begin
        Base.$head(a::SearchPattern,b::SearchPattern)=SearchCall($head,(a,b))
        Base.$head(a::SearchPattern,b::SearchExpression)=SearchCall($head,(a,b))
        Base.$head(a::SearchExpression,b::SearchPattern)=SearchCall($head,(a,b))
    end
end
Base.literal_pow(::typeof(^),a::SearchPattern,::Val{n}) where {n}=SearchCall(^,(a,n))
for head in (:exp,:sin,:cos,:adjoint)
    @eval Base.$head(a::SearchPattern)=SearchCall($head,(a,))
end
tensor(a::SearchPattern,b::SearchPattern)=SearchCall(tensor,(a,b))
tensor(a::SearchPattern,b::QExpr)=SearchCall(tensor,(a,b))
tensor(a::QExpr,b::SearchPattern)=SearchCall(tensor,(a,b))

# Treat an evaluated operand as a literal even when it is itself a call.
native_search_lhs(x)=SymbolicUtils.Slot(gensym(:literal),node->isequal(node,x))
native_search_lhs(::SearchWildcard)=SymbolicUtils.Slot(gensym(:wildcard))
native_search_lhs(p::SearchCall)=SymbolicUtils.term(p.head,map(native_search_lhs,p.arguments)...;
    type=SymbolicUtils.Any,shape=SymbolicUtils.ShapeVecT())
function native_search_rule(p::SearchPattern)
    lhs=native_search_lhs(p)
    SymbolicUtils.Rule(:(search_pattern => true),lhs,
        SymbolicUtils.matcher(lhs,SymbolicUtils.permutations), _->true,SymbolicUtils.rule_depth(lhs))
end

"""
    find(expr, pattern)

Return matching operator or scalar subexpressions in tree preorder. The root
is considered first. Structurally equal matches appear once, in order of
first occurrence. An ordinary expression is compared with `isequal`. Pass a
function such as `cos` to match call nodes with that exact head. Use `@...` in supported calls to
match one subtree. A rule made with `@pattern` or
`SymbolicUtils.@rule` matches when it returns a value other than `nothing`.
Results contain the matched nodes themselves. No rewriting or simplification
is performed. The traversal follows expression arguments, including symbolic
coefficients, and skips metadata such as signatures and labels.
"""
find(x::SearchExpression,target)=find_nodes((node,_)->isequal(node,target),x)
find(x::SearchExpression,head::Function)=find_nodes((_,tree)->TI.iscall(tree) && TI.operation(tree)===head,x)
find(x::SearchExpression,rule::SymbolicUtils.Rule)=find_nodes((node,_)->rule(node)!==nothing,x)
find(x::SearchExpression,pattern::SearchPattern)=find(x,native_search_rule(pattern))

function find_nodes(matches,x)
    results=SearchExpression[]
    find_nodes!(results,Set{SearchExpression}(),matches,x)
    results
end

function find_nodes!(results,seen,matches,x::SearchExpression)
    tree=x isa QExpr ? x : SymbolicUtils.unwrap(x)
    if tree isa SymbolicUtils.BasicSymbolic && SymbolicUtils.isconst(tree)
        return find_nodes!(results,seen,matches,SymbolicUtils.unwrap_const(tree))
    end
    node=x isa SymbolicUtils.BasicSymbolic ? Symbolics.wrap(x) : x
    if matches(node,tree) && !(node in seen)
        push!(seen,node)
        push!(results,node)
    end
    if node isa Complex
        find_nodes!(results,seen,matches,real(node))
        find_nodes!(results,seen,matches,imag(node))
    elseif TI.iscall(tree)
        for child in TI.arguments(tree)
            find_nodes!(results,seen,matches,child)
        end
    end
    results
end
find_nodes!(results,seen,matches,x)=results
