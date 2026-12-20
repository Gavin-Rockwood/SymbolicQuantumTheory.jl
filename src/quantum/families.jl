"""The half-integer lattice at or above the supplied lower bound."""
struct HalfIntegers{T}
    lower::T
end

HalfIntegers() = HalfIntegers(0)

struct FamilyRange{L,S,U}
    lower::L
    step::S
    upper::U
    half_lattice::Bool
    terminal_lattice::Bool
end

FamilyRange(lower, step, upper) = FamilyRange(lower, step, upper, false, false)

function family_label_is_real(value)
    return ((value isa Integer && !(value isa Bool)) || value isa Rational) ||
           (value isa Symbolics.Num && belongs(value, RealField()))
end

function family_domain_accepts(domain::HalfIntegers, value)
    family_label_is_real(value) && family_label_is_real(domain.lower) || return false
    twice = Symbolics.value(2 * value)
    gap = Symbolics.value(value - domain.lower)
    return (!(twice isa Real) || isinteger(twice)) && (!(gap isa Real) || gap >= 0)
end

function family_domain_accepts(domain::FamilyRange, value)
    family_label_is_real(value) && family_label_is_real(domain.lower) &&
        family_label_is_real(domain.upper) || return false
    step = Symbolics.value(domain.step)
    step isa Real && isfinite(step) && !iszero(step) ||
        throw(ArgumentError("a basis range needs a known finite nonzero step"))
    offset = Symbolics.value(value - domain.lower)
    remaining = Symbolics.value(domain.upper - value)
    if domain.half_lattice
        twice = Symbolics.value(2 * value)
        twice isa Real && !isinteger(twice) && return false
    end
    if offset isa Real
        (iszero(offset) || sign(offset) == sign(step)) && iszero(rem(offset, step)) ||
            return false
    end
    remaining isa Real || return true
    iszero(remaining) || sign(remaining) == sign(step) || return false
    span = Symbolics.value(domain.upper - domain.lower)
    if domain.terminal_lattice || (span isa Real && iszero(rem(span, step)))
        return iszero(rem(remaining, step))
    end
    return true
end

function family_domain_accepts(domain::AbstractRange, value)
    isempty(domain) && return false
    return family_domain_accepts(FamilyRange(first(domain), step(domain), last(domain)), value)
end

function family_domain_accepts(domain, value)
    family_label_is_real(value) || return false
    return (value in domain) === true
end

function check_family_label(name, domain, value)
    family_domain_accepts(domain, value) ||
        throw(ArgumentError("basis label $name does not belong to its declared domain"))
    return nothing
end

function exact_family_root(value::Union{Integer,Rational})
    value >= 0 || throw(DomainError(value, "a real square root needs a nonnegative radicand"))
    num, den = numerator(value), denominator(value)
    a, b = isqrt(num), isqrt(den)
    if a * a == num && b * b == den
        return isone(b) ? a : a // b
    end
    return Symbolics.Num(SymbolicUtils.term(sqrt, value; type=Real))
end

function exact_family_root(value::Symbolics.Num)
    literal = Symbolics.value(value)
    return literal isa Union{Integer,Rational} ? exact_family_root(literal) : sqrt(value)
end

exact_family_root(value) = sqrt(value)

# A zero transition weight agrees with the zero ket before a shifted label
# is constructed. This uses the same scalar zero check as core arithmetic.
apply_family_weight(weight, target) = is_additive_zero(weight) ? 0 : weight * target()

function signed_half_label(expression, half_labels)
    expression isa Symbol && expression in half_labels && return (expression, 1)
    if expression isa Expr && expression.head === :call && length(expression.args) == 2 &&
       first(expression.args) === :- && last(expression.args) in half_labels
        return last(expression.args), -1
    end
    return nothing
end

function family_range_expression(expression, half_labels)
    if expression isa Expr && expression.head === :call && first(expression.args) === Symbol(":")
        arguments = expression.args[2:end]
        if length(arguments) in (2, 3)
            lower, upper = first(arguments), last(arguments)
            step = length(arguments) == 2 ? 1 : arguments[2]
            start = signed_half_label(lower, half_labels)
            finish = signed_half_label(upper, half_labels)
            half_lattice = start !== nothing && step isa Integer
            terminal_lattice = half_lattice && abs(step) == 1 &&
                               finish !== nothing && first(start) === first(finish)
            return Expr(:call, GlobalRef(@__MODULE__, :FamilyRange),
                        lower, step, upper, half_lattice, terminal_lattice)
        end
    end
    return expression
end

function read_quantum_basis(section)
    length(section.args) == 4 ||
        throw(ArgumentError("@basis expects a family signature and a rule block"))
    signature, body = section.args[3:4]
    signature isa Expr && signature.head === :call && first(signature.args) isa Symbol ||
        throw(ArgumentError("write @basis family(label ∈ domain, ...)"))
    name = first(signature.args)
    labels, domains, half_labels = Symbol[], Any[], Symbol[]
    for binding in signature.args[2:end]
        binding isa Expr && binding.head === :call && length(binding.args) == 3 &&
            first(binding.args) in (:∈, :in) && binding.args[2] isa Symbol ||
            throw(ArgumentError("each basis label needs a declared domain"))
        label, domain = binding.args[2:3]
        push!(labels, label)
        push!(domains, family_range_expression(domain, half_labels))
        if domain isa Expr && domain.head === :call && first(domain.args) === :HalfIntegers
            push!(half_labels, label)
        end
    end
    !isempty(labels) && allunique(labels) ||
        throw(ArgumentError("a basis requires distinct label names"))
    entries = Tuple{Bool,Symbol,Any}[]
    for rule in algebra_macro_entries!(Any[], body)
        rule isa Expr && rule.head === :macrocall && length(rule.args) == 3 &&
            first(rule.args) in (Symbol("@eigen"), Symbol("@action")) ||
            throw(ArgumentError("@basis rules use @eigen or @action"))
        pair = last(rule.args)
        pair isa Expr && pair.head === :call && length(pair.args) == 3 &&
            first(pair.args) === :(=>) && pair.args[2] isa Symbol ||
            throw(ArgumentError("a basis rule has the form operator => result"))
        push!(entries, (first(rule.args) === Symbol("@eigen"), pair.args[2], pair.args[3]))
    end
    return (; name, labels, domains, entries)
end

function family_action_expression(expression, names)
    expression isa Expr || return expression
    expression.head === :quote && return expression
    arguments = map(argument -> family_action_expression(argument, names), expression.args)
    if expression.head === :call && first(arguments) === :sqrt
        return Expr(:call, GlobalRef(@__MODULE__, :exact_family_root), arguments[2:end]...)
    end
    if expression.head === :call && first(arguments) === :*
        factors = arguments[2:end]
        final = last(factors)
        if length(factors) > 1 && final isa Expr && final.head === :call &&
           first(final.args) in names
            remaining = factors[1:end-1]
            weight = length(remaining) == 1 ? only(remaining) : Expr(:call, :*, remaining...)
            target = Expr(:->, Expr(:tuple), final)
            return Expr(:call, GlobalRef(@__MODULE__, :apply_family_weight), weight, target)
        end
    end
    return Expr(expression.head, arguments...)
end

function family_capture_names!(names, expression, exclusions)
    if expression isa Symbol
        if Base.isidentifier(String(expression)) && !(expression in exclusions)
            push!(names, expression)
        end
    elseif expression isa Expr && expression.head !== :quote
        for argument in expression.args
            family_capture_names!(names, argument, exclusions)
        end
    end
    return names
end

"""
Lower the quantum declaration form of `@algebra Name [space]`. Declare map
names with `@operator` and one indexed family with
`@basis family(label ∈ domain, ...) begin ... end`. Within the family,
`@eigen T => scalar` scales its selected ket and `@action T => value`
supplies a transition. Ranges can depend on earlier labels.
"""
function quantum_algebra_macro(name::Symbol, arguments...)
    supplied = length(arguments) == 2 ? first(arguments) : nothing
    operators, bases = Symbol[], Any[]
    products, actions, commutators = Any[], Any[], Any[]
    for section in algebra_macro_entries!(Any[], last(arguments))
        section isa Expr && section.head === :macrocall ||
            throw(ArgumentError("@algebra expects declaration sections"))
        kind = first(section.args)
        if kind === Symbol("@operator")
            for entry in section.args[3:end]
                for item in algebra_macro_entries!(Any[], entry)
                    item isa Symbol || throw(ArgumentError("@operator expects names"))
                    push!(operators, item)
                end
            end
        elseif kind === Symbol("@basis")
            push!(bases, read_quantum_basis(section))
        elseif length(section.args) == 3
            destination = if kind === Symbol("@products")
                products
            elseif kind === Symbol("@actions")
                actions
            elseif kind === Symbol("@commutators")
                commutators
            else
                throw(ArgumentError("unknown declaration section $kind"))
            end
            algebra_macro_entries!(destination, last(section.args))
        else
            throw(ArgumentError("invalid declaration section $kind"))
        end
    end

    basis_names = map(basis -> basis.name, bases)
    length(bases) <= 1 ||
        throw(ArgumentError("declare one basis per quantum algebra"))
    allunique((name, operators..., basis_names...)) ||
        throw(ArgumentError("algebra, operator, and basis names must be distinct"))
    for basis in bases
        any(label -> label in (name, operators..., basis_names...), basis.labels) &&
            throw(ArgumentError("basis labels must differ from algebra, operator, and basis names"))
    end
    for basis in bases, (_, op, _) in basis.entries
        op in operators || throw(ArgumentError("basis rule names an undeclared operator $op"))
    end

    space = gensym(:space)
    algebra = gensym(:algebra)
    raw_families = map(_ -> gensym(:family), bases)
    definitions = Any[]
    captures = Symbol[]
    exclusions = (operators..., basis_names...)
    for (basis, family) in zip(bases, raw_families)
        label_scope = (exclusions..., basis.labels...)
        checks = Any[]
        for (label, domain) in zip(basis.labels, basis.domains)
            family_capture_names!(captures, domain, label_scope)
            push!(checks, :($(GlobalRef(@__MODULE__, :check_family_label))(
                               $(QuoteNode(label)), $domain, $label)))
        end
        label_tuple = Expr(:tuple, basis.labels...)
        value = :($(GlobalRef(@__MODULE__, :ket))($label_tuple, $space))
        push!(definitions, :($family = $(Expr(:->, label_tuple, Expr(:block, checks..., value)))))
        push!(definitions, :(local $(basis.name) = $family))
    end

    for (basis, family) in zip(bases, raw_families)
        rules = Any[]
        for (eigen, op, rhs) in basis.entries
            body = eigen ? :($rhs * $(basis.name)($(basis.labels...))) : rhs
            expression = family_action_expression(body, basis_names)
            family_capture_names!(captures, expression, (exclusions..., basis.labels...))
            callback = Expr(:->, Expr(:tuple, basis.labels...), expression)
            push!(rules, :($op => $callback))
        end
        family_actions = Expr(:tuple, rules...)
        rule_call = :($(GlobalRef(@__MODULE__, :basis_rules))($space, $family, $family_actions))
        push!(actions, Expr(:..., rule_call))
    end

    outer = Expr(:tuple, name, operators..., basis_names...)
    result = Any[algebra]
    bind = GlobalRef(@__MODULE__, :bind_algebra)
    append!(result, [:($bind($op, $algebra)) for op in operators])
    for family in raw_families
        labels = gensym(:labels)
        push!(result, :(($labels...) -> $bind($family($labels...), $algebra)))
    end

    initial_space = supplied === nothing ?
        :($(GlobalRef(@__MODULE__, :HilbertSpace))($(QuoteNode(name)))) : supplied
    operator_definitions = [:(local $op = $(GlobalRef(@__MODULE__, :operator))($(QuoteNode(op)), $space))
                            for op in operators]
    captures = unique(captures)
    capture_bindings = [Expr(:(=), entry, entry) for entry in captures]
    constructor = GlobalRef(@__MODULE__, :QAlgebra)
    body = quote
        $(GlobalRef(@__MODULE__, :check_defining_data))($(Expr(:tuple, captures...)))
        $(operator_definitions...)
        $(definitions...)
        $algebra = $constructor($space; products=$(Expr(:tuple, products...)),
                               actions=$(Expr(:tuple, actions...)),
                               commutators=$(Expr(:tuple, commutators...)))
        $(Expr(:tuple, result...))
    end
    bindings = Expr(:block, :($space = $initial_space), capture_bindings...)
    return esc(Expr(:(=), outer, Expr(:let, bindings, body)))
end
