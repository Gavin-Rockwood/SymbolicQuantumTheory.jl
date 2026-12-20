stored_term_prefix(term::QExpr)=term.op===:scale ? term.args : scalar_prefix(term)

function proportional_term_body(term::QExpr)
    _,body=stored_term_prefix(term)
    body===term ? term : proportional_term_body(body)
end

function stored_term_coefficient(term::QExpr)
    prefactor,body=stored_term_prefix(term)
    body===term && return 1
    inner=stored_term_coefficient(body)
    scalarone(inner) ? prefactor : prefactor*inner
end

"""
    coefficient(term)

Return the stored scalar prefactor of one term. An unscaled nonzero term
has coefficient `1` and a zero expression has coefficient `0`. A scalar
input, including a formal overlap, is returned directly. The identity has
coefficient `1`.

Select individual terms with `terms` before calling this on an operator sum.
A stored scalar multiple of a grouped sum, such as `α*(A+B)`, is a
single term with coefficient `α`. No expansion or simplification is run.
"""
coefficient(x::Number)=x
function coefficient(term::QExpr)
    term.op===:zero && return 0
    term.op in (:identity,:globalidentity) && return 1
    isscalar(term) && return term
    term.op===:add && throw(ArgumentError("coefficient expects one term; select terms first with terms(expr; proportional_to=N)"))
    stored_term_coefficient(term)
end

"""
    terms(H::QExpr; proportional_to=N)

Return the complete additive terms of `H` whose stored operator bodies are
structurally equal to `N` after removing scalar coefficients. The target
must be a nonzero, unscaled operator or non-scalar typed map. A single term
is considered on its own. A zero expression has no matching terms.

The returned terms retain their coefficients and their order. This search
does not expand, regroup, or simplify `H`.
"""
function terms(H::QExpr;proportional_to=nothing)
    proportional_to===nothing && return invoke(terms,Tuple{Any},H)
    N=proportional_to
    N isa QExpr && (isoperator(N) || (ismorphism(N) && !isscalar(N))) && N.op!==:zero ||
        throw(ArgumentError("proportional_to requires a nonzero operator or non-scalar typed map"))
    isequal(proportional_term_body(N),N) ||
        throw(ArgumentError("proportional_to requires an unscaled operator or map"))
    H.op===:zero && return QExpr[]
    candidates=H.op===:add ? H.args : (H,)
    QExpr[t for t in candidates if isequal(proportional_term_body(t),N)]
end
