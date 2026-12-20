"""A directed representation change. Individual changes declare their supported actions."""
abstract type RewriteTransformation end
rewrite_action(f::RewriteTransformation,x)=throw(ArgumentError(
    "no rewrite action for $(typeof(f)) on $(typeof(x))"))

"""Explicit generator images on one space, using ordinary same-signature reconstruction."""
struct GeneratorRewrite <: RewriteTransformation
    space::AbstractSpace
    images::Tuple
    function GeneratorRewrite(space::AbstractSpace,images)
        entries=Tuple(images)
        seen=Set{QExpr}()
        checked=map(entries) do entry
            entry isa Pair || throw(ArgumentError("generator images must be pairs"))
            atom,image=entry
            atom isa QExpr && isgen(atom) && atom.atom.data.space==space ||
                throw(ArgumentError("generator image key must be a generator of the declared source"))
            atom in seen && throw(ArgumentError("duplicate generator image"))
            push!(seen,atom)
            atom=>validate_replacement(atom,image)
        end
        new(space,checked)
    end
end
domain(f::GeneratorRewrite)=f.space
codomain(f::GeneratorRewrite)=f.space
function rewrite_action(f::GeneratorRewrite,x)
    replace_once(x) do node
        for (atom,image) in f.images
            isequal(node,atom) && return Some(image)
        end
        nothing
    end
end

struct RewriteComposition{F<:RewriteTransformation,G<:RewriteTransformation} <: RewriteTransformation
    outer::F
    inner::G
end
domain(f::RewriteComposition)=domain(f.inner)
codomain(f::RewriteComposition)=codomain(f.outer)
geometry_conditions(f::RewriteComposition)=Tuple(unique((geometry_conditions(f.inner)...,geometry_conditions(f.outer)...)))
function compose(f::RewriteTransformation,g::RewriteTransformation)
    domain(f)==codomain(g) || throw(ArgumentError("rewrite transformations have incompatible intermediate endpoints"))
    RewriteComposition(f,g)
end
rewrite_action(f::RewriteComposition,x)=rewrite_action(f.outer,rewrite_action(f.inner,x))
