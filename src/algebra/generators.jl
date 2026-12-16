function generator(h,name;label=nothing)
    raw(:atom,(),Signature(h,h); atom=QAtomic(:generator,(spacekey(h),name,label),name,(space=h,label=label)))
end

struct OperatorNamespace{H,L}
    space::H
    label::L
end

const DERIVED_OPERATOR_PATH = gensym(:derived_operator_path)

function operator_namespace(h, label=nothing)
    alg = algebra(h)
    isempty(alg.derived) || return OperatorNamespace(h, label)
    names = alg.generators
    return NamedTuple{names}(map(name -> generator(h, name; label), names))
end

"""
Return the generators and derived operators available on a space. Derived
operators are resolved on access, and cyclic dependencies raise an error
when a member of the cycle is requested.
"""
operators(h::AbstractSpace) = operator_namespace(h)

function Base.keys(o::OperatorNamespace)
    alg = algebra(getfield(o, :space))
    return (alg.generators..., keys(alg.derived)...)
end
Base.propertynames(o::OperatorNamespace, private::Bool=false) = keys(o)
Base.haskey(o::OperatorNamespace, name::Symbol) = name in keys(o)
Base.length(o::OperatorNamespace) = length(keys(o))
Base.values(o::OperatorNamespace) = map(name -> o[name], keys(o))
Base.pairs(o::OperatorNamespace) = (name => o[name] for name in keys(o))
Base.getindex(o::OperatorNamespace, index::Integer) = o[keys(o)[index]]
function Base.iterate(o::OperatorNamespace, i=1)
    i > length(o) && return nothing
    return o[i], i+1
end
Base.getproperty(o::OperatorNamespace, name::Symbol) = o[name]

function Base.getindex(o::OperatorNamespace, name::Symbol)
    h, label = getfield(o, :space), getfield(o, :label)
    alg = algebra(h)
    name in alg.generators && return generator(h, name; label)
    haskey(alg.derived, name) || throw(ArgumentError("unknown operator $name"))
    # A builder can simplify a product whose rule requests another derived
    # name through a fresh namespace. Keep the path across that nested call.
    dependencies = get(task_local_storage(), DERIVED_OPERATOR_PATH, ())
    entry = (; space=spacekey(h), label, name)
    if any(dependency -> isequal(entry, dependency), dependencies)
        path = join(map(dependency -> dependency.name, (dependencies..., entry)), " -> ")
        throw(ArgumentError("cyclic derived operators: $path"))
    end
    builder = alg.derived[name]
    applicable(builder, o) || throw(ArgumentError("derived operator $name must accept the operator namespace"))
    result = task_local_storage(DERIVED_OPERATOR_PATH, (dependencies..., entry)) do
        builder(o)
    end
    result isa QExpr && isoperator(result) && isequal(signature(result), Signature(h,h)) ||
        throw(ArgumentError("derived operator $name must be an endomorphism on its space"))
    return result
end

function generator_adjoint(x)
    pair = get(algebra(x.atom.data.space).adjoints, x.atom.name, nothing)
    pair === nothing && return raw(:adjoint, (x,), Signature(x.sig.right, x.sig.left))
    return generator(x.atom.data.space, pair; label=x.atom.data.label)
end
isgen(x) = x isa QExpr && x.atom!==nothing && x.atom.kind===:generator

function owns_generator(x, product_rule)
    isgen(x) || return false
    any(p -> p.callback === product_rule && x.atom.name in p.names,
        algebra(x.atom.data.space).products)
end

function same_algebra_generators(a, b, product_rule)
    return owns_generator(a, product_rule) && owns_generator(b, product_rule) &&
        isequal(a.atom.data.space, b.atom.data.space)
end

function derived_operators(h::AbstractSpace)
    names = derived_operators(algebra(h))
    namespace = operators(h)
    return NamedTuple{names}(map(name -> namespace[name], names))
end

function generator_rule_replacement(entry, a, b, h, label)
    location = entry.rule.location
    rhs = entry.rule.build(operator_namespace(h, label))
    product = raw(:mul, (a,b), Signature(h,h))
    replacement = try
        validate_replacement(product, rhs)
    catch error
        error isa ArgumentError || rethrow()
        rule_error(location, sprint(showerror, error))
    end
    entry.kind === :product && return replacement
    entry.kind === :commutation && return b*a + replacement
    isequal(a,b) && return replacement / 2
    return replacement - b*a
end

function layer_generator_product(a, b, layer, products)
    isgen(a) && isgen(b) || return nothing
    h = a.atom.data.space
    isequal(h, b.atom.data.space) && algebra(h).products === products || return nothing
    x, y = a.atom.name, b.atom.name
    x in layer.names && y in layer.names || return nothing
    label = a.atom.data.label
    if isequal(label, b.atom.data.label)
        entry = get(get(layer.exact, x, (;)), y, nothing)
        entry === nothing && (entry = get(get(layer.brackets, x, (;)), y, nothing))
        entry === nothing || return generator_rule_replacement(entry, a, b, h, label)
    end
    return layer.callback === nothing ? nothing : layer.callback(a,b)
end

# Use the owner's rule chain even when another space contributes default rules
# to the same simplification.
function generator_product_rule(layer, products)
    return SymbolicUtils.@rule (~a * ~b) => layer_generator_product(~a, ~b, layer, products)
end
