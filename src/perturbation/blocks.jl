# Rational coefficient normalization is important for verifying energy-denominator
# equations. Quantum ordering remains the responsibility of normalform.
function sw_scalar(x)
    x isa Complex && return sw_scalar(real(x))+im*sw_scalar(imag(x))
    Symbolics.simplify(Symbolics.simplify_fractions(Symbolics.expand(x)))
end
sw_scalar_zero(x) = scalarzero(sw_scalar(x))

function sw_normal(x::QExpr,space;kwargs...)
    value=normalform(x;space,kwargs...)
    result=zerooperator(space)
    for term in (value.op===:add ? value.args : (value,))
        if term.op===:scale
            result += sw_scalar(term.args[1])*term.args[2]
        else
            result += term
        end
    end
    result
end
sw_zero(x::QExpr,space;kwargs...) = sw_normal(x,space;kwargs...).op===:zero

"""
    BlockDecomposition(space, diagonal)
    BlockDecomposition(projectors::Tuple; max_steps=100000, max_terms=10000, max_depth=256)

Declare a linear, adjoint-preserving projection onto retained operator blocks.
`diagonal(A)` must return an operator on the full space (or a scalar identity).
The complementary off-diagonal part is `A-diagonal(A)`. Callback linearity is a
contract; idempotence and adjoint consistency are checked on inputs used by SW.
Alternatively supply a complete tuple of orthogonal Hermitian projectors. They
are validated symbolically, and diagonal(A) is the sum of P*A*P over the tuple.
This does not identify retained blocks with smaller Hilbert spaces.
"""
struct BlockDecomposition{F,P}
    space::Union{Tuple,MapObject,StateSpaceModel}
    diagonal::F
    projectors::P
end
BlockDecomposition(space,diagonal) = BlockDecomposition(space isa Union{MapObject,StateSpaceModel} ? space : boundary(space),diagonal,nothing)

block_time(f)=nothing
block_apply(f,x;kwargs...)=f(x)
function block_normal(x,decomposition;kwargs...)
    t=block_time(decomposition.diagonal)
    t===nothing ? sw_normal(x,decomposition.space;kwargs...) : time_clean(x,t,decomposition.space;kwargs...)
end
function block_value(x,decomposition;kwargs...)
    full=decomposition.space
    if x isa Number
        return sw_scalar(x)*identityoperator(full)
    end
    x isa QExpr && isendo(x) && isequal(x.sig,ambient_signature(full)) ||
        throw(ArgumentError("block map must return an endomorphism with the ambient signature"))
    block_normal(x,decomposition;kwargs...)
end

"""Return the retained block-diagonal part of an operator, embedded in the declared space."""
function diagonalpart(x::QExpr,decomposition::BlockDecomposition;kwargs...)
    input=block_normal(x,decomposition;kwargs...)
    block_value(block_apply(decomposition.diagonal,input;kwargs...),decomposition;kwargs...)
end

"""Return the couplings between blocks selected for elimination."""
function offdiagonalpart(x::QExpr,decomposition::BlockDecomposition;kwargs...)
    input=block_normal(x,decomposition;kwargs...)
    block_normal(input-diagonalpart(input,decomposition;kwargs...),decomposition;kwargs...)
end

function check_block_map(x,decomposition;kwargs...)
    value=block_normal(x,decomposition;kwargs...)
    clean(a)=block_normal(a,decomposition;kwargs...)
    diagonal=diagonalpart(value,decomposition;kwargs...)
    clean(diagonalpart(diagonal,decomposition;kwargs...)-diagonal).op===:zero ||
        throw(ArgumentError("block map is not idempotent on $value"))
    clean(diagonalpart(adjoint(value),decomposition;kwargs...)-adjoint(diagonal)).op===:zero ||
        throw(ArgumentError("block map does not preserve adjoints on $value"))
    off=clean(value-diagonal)
    clean(diagonalpart(off,decomposition;kwargs...)).op===:zero ||
        throw(ArgumentError("block map does not annihilate its complementary part on $value"))
    diagonal,off
end

function BlockDecomposition(projectors::Tuple;kwargs...)
    isempty(projectors) && throw(ArgumentError("supply at least one projector"))
    full=normalform_space(projectors,nothing)
    ps=map(p->sw_normal(p,full;kwargs...),projectors)
    for (i,p) in enumerate(ps)
        sw_zero(p-adjoint(p),full;kwargs...) && sw_zero(p*p-p,full;kwargs...) ||
            throw(ArgumentError("projector $i is not provably Hermitian and idempotent"))
        for j in 1:i-1
            sw_zero(p*ps[j],full;kwargs...) || throw(ArgumentError("projectors $i and $j are not orthogonal"))
        end
    end
    sw_zero(foldl(+,ps)-identityoperator(full),full;kwargs...) ||
        throw(ArgumentError("projectors must sum to the ambient identity"))
    diagonal = a -> foldl(+,(p*a*p for p in ps))
    BlockDecomposition(full,diagonal,ps)
end
