historical_basis(target) = target===:ladder || target===:quadrature
function algebra_recognizes_basis(a::Algebra,target)
    targets=a.basis_targets
    targets===nothing ? historical_basis(target) : target in targets
end

function convert_representation(x,target;expand=false,space=nothing)
    recognized=historical_basis(target) || (space!==nothing && algebra_recognizes_basis(algebra(space),target))
    match(node)=begin
        isgen(node) || return nothing
        space===nothing || node.atom.data.space==space || return nothing
        alg=algebra(node.atom.data.space)
        algebra_recognizes_basis(alg,target) || return nothing
        recognized=true
        value=alg.representation(node,target)
        value===nothing ? nothing : Some(validate_replacement(node,value))
    end
    converted=replace_once(match,x)
    recognized || throw(ArgumentError("no selected algebra declares the operator basis $target"))
    expand ? distribute_quantum(converted) : converted
end

"""
    rewrite(expr; basis, space=nothing)
    rewrite(expr; transformation)

Substitute declared generators into an algebra-declared operator basis in one
pass. The historical `:ladder` and `:quadrature` requests remain accepted even
when no selected algebra converts them. Custom targets require at least one
recognizing selected algebra. In a mixed expression unsupported generators
are left alone. Inserted replacements are not revisited. Updated arguments are
passed back to their operation's constructor; only its implicit rules apply.
There is no additional normalization, expansion, or coefficient factoring.
Call `expand` or `simplify` separately when an algebraic reduction is wanted.

Here basis means operator basis, not a Hilbert-space basis or unitary frame.
`space` selects one quantum space by identity; unrelated generators are left
alone. The expression is not embedded into that space.

An explicit transformation selects its own source and target and only
performs the actions it supports. Supply exactly one of `basis` and
`transformation`. The `space` selector belongs to the basis shorthand only.
"""
function rewrite(x;basis=nothing,space=nothing,transformation=nothing)
    if transformation!==nothing
        basis===nothing && space===nothing ||
            throw(ArgumentError("an explicit transformation cannot be combined with basis or space"))
        transformation isa RewriteTransformation ||
            throw(ArgumentError("expected a declared rewrite transformation"))
        return rewrite_action(transformation,x)
    end
    basis isa Symbol || throw(ArgumentError("operator basis must be a symbol"))
    space===nothing || space isa AbstractSpace || throw(ArgumentError("space must be an explicit quantum space with declared generator conversions"))
    convert_representation(x,basis;space)
end

# Historical aliases retain their explicitly requested distribution option.
to_ladder(x;expand=false)=convert_representation(x,:ladder;expand)
to_quadrature(x;expand=false)=convert_representation(x,:quadrature;expand)
