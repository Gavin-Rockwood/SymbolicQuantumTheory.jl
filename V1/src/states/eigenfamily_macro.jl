"""
    EigenFamilyTemplate

A reusable eigenfamily declaration created by the deferred form of
[`@eigenfamily`](@ref) or by `EigenFamily(name::Symbol; ...)`. Calling a
template with a space constructs a fresh [`EigenFamily`](@ref) on that space.
Pass a template as a named entry in `Algebra(; families=...)` to access the
registered family with `eigenfamily(space, name)` or `eigenfamilies(space)`.
"""
struct EigenFamilyTemplate{Build}
    name::Symbol
    build::Build
end

function (template::EigenFamilyTemplate)(space::AbstractSpace)
    family = template.build(space)
    family isa EigenFamily && isequal(family.space, space) ||
        throw(ArgumentError("family $(template.name) must be an EigenFamily on the requested space"))
    family
end

struct FamilyOperatorNamespace{Operators}
    family::Symbol
    operators::Operators
end

family_operator_namespace(space, name) = FamilyOperatorNamespace(name, operators(space))

Base.keys(namespace::FamilyOperatorNamespace) = keys(getfield(namespace, :operators))
Base.propertynames(namespace::FamilyOperatorNamespace, private::Bool=false) = keys(namespace)
Base.haskey(namespace::FamilyOperatorNamespace, name::Symbol) = haskey(getfield(namespace, :operators), name)
Base.getproperty(namespace::FamilyOperatorNamespace, name::Symbol) = namespace[name]

function Base.getindex(namespace::FamilyOperatorNamespace, name::Symbol)
    haskey(namespace, name) ||
        throw(ArgumentError("family $(getfield(namespace, :family)) requires a generator named $name"))
    getfield(namespace, :operators)[name]
end

"""
    @eigenfamily name(label::Type, ...) begin
        orthogonal = true
        observable * name(label, ...) => eigenvalue * name(label, ...)
        operator * name(label, ...) => ket_expression
    end
    @eigenfamily name(label::Type, ...) operators=o begin
        o.observable * name(label, ...) => eigenvalue * name(label, ...)
        o.operator * name(label, ...) => ket_expression
    end

The eager form binds a callable, independent [`EigenFamily`](@ref) in the surrounding scope.
An untyped label accepts any type. Write at least one spectral equation,
with the declared ket unchanged on the right, optionally multiplied by a
scalar. Additional equations can express actions using other members of the
family. Each right-hand side can use the labels and values from the enclosing
scope, and the operators can be composite expressions. Optional family
settings include `orthogonal`, `normalized`, `normalization_convention`,
`notation`, and `validator`.

```julia
@eigenfamily charge(n::Int) begin
    orthogonal = true
    o.charge * charge(n) => n * charge(n)
    o.jump * charge(n) => (charge(n + 1) + charge(n - 1)) / 2
end
```

Use `operators=o` to bind an [`EigenFamilyTemplate`](@ref) before a space is
available. The block's `o` refers to the declared generators in the space
used to instantiate the template. The algebra must declare those generators.
Operator expressions on the left are evaluated when the family is built.
The right-hand sides are evaluated when their eigenvalue or action is used.

```julia
@eigenfamily charge(n::Int) operators=o begin
    orthogonal = true
    o.charge * charge(n) => n * charge(n)
    o.jump * charge(n) => (charge(n + 1) + charge(n - 1)) / 2
end
alg = Algebra(generators=(:charge, :jump), families=(charge=charge,))
h = HilbertSpace(:island; algebra=alg)
charge_on_h = eigenfamilies(h).charge
```
"""
macro eigenfamily(declaration, args...)
    name, constructor = eigenfamily_declaration(declaration, args...)
    esc(Expr(:(=), name, constructor))
end

function eigenfamily_declaration(declaration, args...)
    length(args) in (1, 2) ||
        eigenfamily_syntax_error("expected a begin ... end block with an optional operators=o before it")
    Meta.isexpr(declaration, :call) && eigenfamily_name(first(declaration.args)) ||
        eigenfamily_syntax_error("expected a declaration such as name(label::Type)")
    name = first(declaration.args)
    labels, types = eigenfamily_label_syntax(name, declaration.args[2:end])
    namespace = length(args) == 2 ? eigenfamily_namespace(first(args), name, labels) : nothing
    ket_call = Expr(:call, name, labels...)
    body = last(args)
    Meta.isexpr(body, :block) || eigenfamily_syntax_error("expected a begin ... end block")

    observables, eigenvalues, actions, options = Any[], Expr[], Expr[], Expr[]
    seen_options = Set{Symbol}()
    for statement in body.args
        statement isa LineNumberNode && continue
        if Meta.isexpr(statement, :(=), 2)
            key, value = statement.args
            key in (:orthogonal, :normalized, :normalization_convention, :notation, :validator) ||
                eigenfamily_syntax_error("unknown family setting $(repr(key))")
            key in seen_options && eigenfamily_syntax_error("duplicate family setting `$key`")
            push!(seen_options, key)
            push!(options, Expr(:kw, key, value))
            continue
        end

        Meta.isexpr(statement, :call, 3) && first(statement.args) === :(=>) ||
            eigenfamily_syntax_error("expected an equation of the form operator * $ket_call => expression")
        _, left, right = statement.args
        Meta.isexpr(left, :call) && length(left.args) >= 3 &&
            first(left.args) === :* && isequal(last(left.args), ket_call) ||
            eigenfamily_syntax_error("the left side must end in operator * $ket_call with the declared labels")
        operator = eigenfamily_product(left.args[2:end-1])
        eigenfamily_contains_call(operator, name) &&
            eigenfamily_syntax_error("the left side must contain only one family ket")

        coefficient = eigenfamily_coefficient(right, ket_call, name)
        if coefficient === nothing
            action = Expr(:->, Expr(:tuple, name, labels...), right)
            push!(actions, Expr(:call, GlobalRef(Base, :(=>)), operator, action))
        else
            push!(observables, operator)
            value = Expr(:call, GlobalRef(@__MODULE__, :eigenfamily_scalar), coefficient)
            push!(eigenvalues, Expr(:->, Expr(:tuple, labels...), value))
        end
    end
    isempty(observables) &&
        eigenfamily_syntax_error("expected at least one spectral equation with $ket_call unchanged on the right")

    keywords = Expr(:parameters, Expr(:kw, :name, QuoteNode(name)),
        Expr(:kw, :labels, Expr(:tuple, types...)),
        Expr(:kw, :eigenvalues, Expr(:tuple, eigenvalues...)),
        Expr(:kw, :actions, Expr(:tuple, actions...)), options...)
    constructor = Expr(:call, GlobalRef(@__MODULE__, :EigenFamily), keywords, observables...)
    if namespace !== nothing
        space = gensym(:space)
        lookup = GlobalRef(@__MODULE__, :family_operator_namespace)
        build = :($space -> let $namespace = $lookup($space, $(QuoteNode(name)))
            $constructor
        end)
        constructor = Expr(:call, GlobalRef(@__MODULE__, :EigenFamilyTemplate), QuoteNode(name), build)
    end
    name, constructor
end

eigenfamily_syntax_error(message) = throw(ArgumentError("@eigenfamily: $message"))

eigenfamily_name(name) =
    name isa Symbol && Base.isidentifier(String(name)) && !all(==('_'), String(name))

function eigenfamily_namespace(option, name, labels)
    Meta.isexpr(option, :(=), 2) && first(option.args) === :operators &&
        eigenfamily_name(last(option.args)) ||
        eigenfamily_syntax_error("expected an operator namespace binding such as operators=o")
    namespace = last(option.args)
    namespace === name && eigenfamily_syntax_error("operator namespace `$namespace` cannot also be the family name")
    namespace in labels && eigenfamily_syntax_error("operator namespace `$namespace` cannot also be a label")
    namespace
end

function eigenfamily_label_syntax(name, declarations)
    labels, types = Symbol[], Any[]
    for declaration in declarations
        label, type = if declaration isa Symbol
            declaration, GlobalRef(Core, :Any)
        elseif Meta.isexpr(declaration, :(::), 2)
            declaration.args
        else
            eigenfamily_syntax_error("expected each label to be a name or name::Type")
        end
        eigenfamily_name(label) ||
            eigenfamily_syntax_error("expected each label to have a usable name")
        label === name && eigenfamily_syntax_error("family name `$name` cannot also be a label")
        label in labels && eigenfamily_syntax_error("duplicate label `$label`")
        push!(labels, label)
        push!(types, type)
    end
    labels, types
end

eigenfamily_product(factors) = length(factors) == 1 ? only(factors) : Expr(:call, :*, factors...)

function eigenfamily_contains_call(expression, name)
    expression isa Expr && expression.head !== :quote || return false
    Meta.isexpr(expression, :call) && first(expression.args) === name && return true
    any(part -> eigenfamily_contains_call(part, name), expression.args)
end

function eigenfamily_coefficient(expression, ket_call, name)
    isequal(expression, ket_call) && return 1
    Meta.isexpr(expression, :call) || return nothing
    if length(expression.args) == 2 && first(expression.args) === :-
        coefficient = eigenfamily_coefficient(expression.args[2], ket_call, name)
        return coefficient === nothing ? nothing : Expr(:call, :-, coefficient)
    end
    length(expression.args) >= 3 && first(expression.args) === :* || return nothing
    factors = expression.args[2:end]
    ket_index = findfirst(factor -> isequal(factor, ket_call), factors)
    ket_index === nothing && return nothing
    deleteat!(factors, ket_index)
    any(factor -> eigenfamily_contains_call(factor, name), factors) && return nothing
    eigenfamily_product(factors)
end

function eigenfamily_scalar(value)
    value isa Number || eigenfamily_syntax_error("the coefficient of an unchanged ket must be a scalar")
    value
end
