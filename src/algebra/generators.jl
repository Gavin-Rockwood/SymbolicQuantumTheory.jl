function generator(h,name;label=nothing)
    raw(:atom,(),Signature(h,h); atom=QAtomic(:generator,(spacekey(h),name,label),name,(space=h,label=label)))
end
function operators(h::AbstractSpace)
    names = algebra(h).generators
    return NamedTuple{names}(map(name -> generator(h, name), names))
end
modeoperators(h::AbstractSpace,label) = (a=generator(h,:a;label),adag=generator(h,:adag;label),n=generator(h,:n;label))
function generator_adjoint(x)
    pair = get(algebra(x.atom.data.space).adjoints, x.atom.name, nothing)
    pair === nothing && return raw(:adjoint, (x,), Signature(x.sig.right, x.sig.left))
    return generator(x.atom.data.space, pair; label=x.atom.data.label)
end
isgen(x) = x isa QExpr && x.atom!==nothing && x.atom.kind===:generator

function owns_generator(x, product_rule)
    return isgen(x) && algebra(x.atom.data.space).product_rule === product_rule &&
        x.atom.name in algebra(x.atom.data.space).generators
end

function same_algebra_generators(a, b, product_rule)
    return owns_generator(a, product_rule) && owns_generator(b, product_rule) &&
        isequal(a.atom.data.space, b.atom.data.space)
end

# Product callbacks become ordinary native rules with space and ownership guards.
function generator_product_rule(product)
    return SymbolicUtils.@rule (~a * ~b) =>
        (same_algebra_generators(~a, ~b, product) ? product(~a, ~b) : nothing)
end
