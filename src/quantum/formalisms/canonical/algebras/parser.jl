function operator_rule_address(expression)
    expression isa Symbol && return (expression, false)
    if expression isa Expr
        if expression.head === Symbol("'") && length(expression.args) == 1 &&
           only(expression.args) isa Symbol
            return (only(expression.args), true)
        elseif expression.head === :call && length(expression.args) == 2 &&
               first(expression.args) === :adjoint && last(expression.args) isa Symbol
            return (last(expression.args), true)
        end
    end
    return nothing
end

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

function read_quantum_basis(section, kind)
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
    entries = Tuple{Bool,Tuple{Symbol,Bool},Any}[]
    parameterized_entries = Tuple{Any,Any}[]
    normalized, orthonormal = false, false
    for rule in algebra_macro_entries!(Any[], body)
        if kind !== :basis && rule isa Expr && rule.head === :macrocall && length(rule.args) == 2
            if first(rule.args) === Symbol("@normalized")
                normalized = true
                continue
            elseif first(rule.args) === Symbol("@orthonormal")
                orthonormal = true
                continue
            end
        end
        rule isa Expr && rule.head === :macrocall && length(rule.args) == 3 &&
            first(rule.args) in (Symbol("@eigen"), Symbol("@action")) ||
            throw(ArgumentError("@basis rules use @eigen or @action"))
        pair = last(rule.args)
        if first(rule.args) === Symbol("@eigen") && pair isa Symbol
            push!(entries, (true, (pair, false), nothing))
            continue
        end
        pair isa Expr && pair.head === :call && length(pair.args) == 3 &&
            first(pair.args) === :(=>) ||
            throw(ArgumentError("a basis rule has the form operator => result"))
        address = operator_rule_address(pair.args[2])
        eigen = first(rule.args) === Symbol("@eigen")
        if address === nothing
            !eigen && operator_family_application(pair.args[2]) !== nothing ||
                throw(ArgumentError("a basis rule needs a named operator or an operator family action"))
            push!(parameterized_entries, (pair.args[2], pair.args[3]))
        else
            push!(entries, (eigen, address, pair.args[3]))
        end
    end
    return (; name, labels, domains, entries, parameterized_entries, kind, normalized, orthonormal)
end

function family_action_expression(expression, names)
    expression isa Expr || return expression
    expression.head in (:quote, :inert, :macrocall) && return expression
    arguments = map(argument -> family_action_expression(argument, names), expression.args)
    if expression.head === :call && length(arguments) == 2 &&
       first(arguments) in (:sqrt, :sin, :cos, :exp)
        return Expr(:call, GlobalRef(@__MODULE__, :exact_scalar_call), arguments...)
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

function declared_operator_expression(address, partners)
    op, adjoint = address
    adjoint || return op
    partner = get(partners, op, nothing)
    return partner === nothing ? Expr(:call, GlobalRef(Base, :adjoint), op) : partner
end

function resolve_formal_adjoints(expression, partners)
    address = operator_rule_address(expression)
    if address !== nothing && address[2] && haskey(partners, address[1])
        return partners[address[1]]
    end
    expression isa Expr && expression.head !== :quote || return expression
    return Expr(expression.head, map(arg -> resolve_formal_adjoints(arg, partners), expression.args)...)
end

function checked_integer_translation(operation, label, step)
    if label isa Integer && step isa Integer
        left, right = promote(label, step)
        return operation === (+) ? Base.Checked.checked_add(left, right) :
               Base.Checked.checked_sub(left, right)
    end
    return operation(label, step)
end

function integer_translation(rhs, family, label; inverse=false)
    rhs isa Expr && rhs.head === :call && length(rhs.args) == 2 &&
        first(rhs.args) === family || return nothing
    shifted = last(rhs.args)
    shifted === label && return Expr(:call, family, label)
    shifted isa Expr && shifted.head === :call && length(shifted.args) == 3 ||
        return nothing
    operation, input, step = shifted.args
    input === label && step isa Integer && !(step isa Bool) || return nothing
    operation in (:+, :-) || return nothing
    if inverse
        operation = operation === :+ ? :- : :+
    end
    shifted_label = Expr(:call, GlobalRef(@__MODULE__, :checked_integer_translation),
                         GlobalRef(Base, operation), label, step)
    return Expr(:call, family, shifted_label)
end

function has_inverse_product(products, addresses)
    return any(products) do rule
        rule isa Expr && rule.head === :call && length(rule.args) == 3 &&
            first(rule.args) === :(=>) || return false
        lhs = rule.args[2]
        lhs isa Expr && lhs.head === :call && length(lhs.args) == 3 &&
            first(lhs.args) === :* || return false
        return map(operator_rule_address, Tuple(lhs.args[2:end])) == addresses
    end
end

function family_mentions_label(expression, labels)
    expression isa Symbol && return expression in labels
    expression isa Expr && expression.head !== :quote || return false
    return any(argument -> family_mentions_label(argument, labels), expression.args)
end

# Encode dependent label references by position and freeze all independent values.
function basis_domain_expression(expression, labels)
    if expression isa Symbol
        index = findfirst(isequal(expression), labels)
        index === nothing || return QuoteNode((:label, index))
    end
    if !family_mentions_label(expression, labels)
        return :((:value, $(GlobalRef(@__MODULE__, :basis_domain_key))($expression)))
    end
    head = expression.head
    head in (:call, :ref, :tuple, :if) || throw(ArgumentError("unsupported dependent basis domain"))
    arguments = expression.args
    if head === :call
        operator = first(arguments)
        family_mentions_label(operator, labels) && throw(ArgumentError("a basis label cannot be a domain operator"))
        resolved = :($(GlobalRef(@__MODULE__, :basis_domain_operator))($operator))
        return Expr(:tuple, QuoteNode(head), resolved,
                    map(arg -> basis_domain_expression(arg, labels), arguments[2:end])...)
    end
    return Expr(:tuple, QuoteNode(head), map(arg -> basis_domain_expression(arg, labels), arguments)...)
end

const QUANTUM_OPERATOR_MARKERS = (Symbol("@operator"), Symbol("@unitary"), Symbol("@hermitian"))
const REMOVED_OBSERVABLE_MARKER = Symbol("@observable")

function is_operator_marker(section)
    section isa Expr && section.head === :macrocall || return false
    marker = first(section.args)
    return marker in QUANTUM_OPERATOR_MARKERS || marker === REMOVED_OBSERVABLE_MARKER
end

function read_operator_declaration(section)
    markers, names = Symbol[], Symbol[]
    function add_marker(entry)
        marker = first(entry.args)
        marker === REMOVED_OBSERVABLE_MARKER &&
            throw(ArgumentError("@observable is no longer a declaration; use @hermitian"))
        push!(markers, marker)
    end
    function read_name_or_list(entry)
        if entry isa Expr && entry.head in (:tuple, :block)
            foreach(read_name_or_list, entry.args)
        elseif entry isa Symbol
            push!(names, entry)
        elseif !(entry isa LineNumberNode)
            throw(ArgumentError("operator declarations expect names"))
        end
    end
    function read(entry)
        if entry isa Expr && entry.head === :tuple
            all(marker -> is_operator_marker(marker) && length(marker.args) == 2,
                entry.args[1:end-1]) && is_operator_marker(last(entry.args)) ||
                throw(ArgumentError("a comma-separated stack must end in a property declaration with names"))
            foreach(add_marker, entry.args[1:end-1])
            read(last(entry.args))
        else
            add_marker(entry)
            arguments = entry.args[3:end]
            if length(arguments) == 1 && is_operator_declaration(only(arguments))
                read(only(arguments))
            else
                foreach(read_name_or_list, arguments)
            end
        end
    end
    read(section)
    isempty(names) && throw(ArgumentError("an operator declaration requires at least one name"))
    allunique(markers) || throw(ArgumentError("repeated operator declaration marker"))
    Symbol("@operator") in markers && length(markers) > 1 &&
        throw(ArgumentError("@operator cannot be stacked with a property declaration"))
    return names, Symbol("@unitary") in markers, Symbol("@hermitian") in markers
end

function is_operator_declaration(section)
    is_operator_marker(section) && return true
    return section isa Expr && section.head === :tuple && !isempty(section.args) &&
           is_operator_marker(first(section.args))
end

function canonical_algebra_section(section)
    is_operator_declaration(section) && return true
    return section isa Expr && section.head === :macrocall &&
           first(section.args) in (Symbol("@basis"), Symbol("@derived"), Symbol("@adjoints"),
                                   Symbol("@family"), Symbol("@eigenfamily"), Symbol("@overlaps"),
                                   Symbol("@trace"), Symbol("@identity"), Symbol("@order"))
end

"""
Lower the quantum declaration form of `@algebra Name [space]`. Declare map
names with `@operator`, `@hermitian` for self-adjoint operators, or `@unitary`. Stack `@unitary @hermitian X` or write
`@unitary, @hermitian X` to declare both properties on `X`. A declaration such as
`@operator D(α) :unitary` creates a callable operator family indexed by scalars.
Property flags also work on a single operator, as in `@operator S :unitary`.
Family arguments on the left of a rule bind the corresponding labels.
Use `@derived` for derived expressions and `@adjoints` for local adjoint pairs.
`@order a' a` gives the preferred left-to-right order for declared operators.
`@trace A = value` declares a scalar trace of the entire local operator `A`.
Indexed signatures such as `f(n ∈ 0:2)` can use `@family`, `@eigenfamily`,
or `@basis`. An `@eigenfamily` supplies nonzero kets and requires at least
one `@eigen` law. A `@basis` supplies a complete orthonormal family.
For either weaker family, `@normalized` fixes each ket's norm to one,
and `@orthonormal` also makes distinct labels orthogonal.
`@eigen T => scalar` scales the selected ket, including for a named derived
operator, and `@action T => value` supplies a transition. Ranges can depend
on earlier labels.
`@overlaps target source data` supplies a finite table or a callback for
the overlap of a target basis ket with a source basis ket.
"""
function quantum_algebra_macro(::Type{CanonicalQuantumMechanics}, caller::Module,
                               name::Symbol, arguments...)
    sections = algebra_macro_sections(arguments)
    if all(section -> section isa Expr && section.head === :macrocall &&
                      first(section.args) in (Symbol("@products"), Symbol("@actions"), Symbol("@commutators")),
           sections)
        constructor = Expr(:curly, GlobalRef(@__MODULE__, :QAlgebra),
                           GlobalRef(@__MODULE__, :CanonicalQuantumMechanics))
        return rule_algebra_macro(name, arguments...; constructor)
    end
    supplied = length(arguments) == 2 ? first(arguments) : nothing
    operators, unitaries, observables, bases = Symbol[], Symbol[], Symbol[], Any[]
    operator_families = NamedTuple[]
    derived, adjoints = Pair{Symbol,Any}[], Pair{Symbol,Symbol}[]
    parameterized_adjoints, identities = Any[], Any[]
    overlaps = Tuple{Symbol,Symbol,Any}[]
    products, actions, commutators, traces, relations = Any[], Any[], Any[], Any[], Any[]
    order = nothing
    for section in sections
        if is_operator_declaration(section)
            specification = read_operator_family_specification(section)
            if specification !== nothing && !isempty(specification.parameters)
                push!(operator_families, specification)
            elseif specification !== nothing
                push!(operators, specification.name)
                :unitary in specification.flags && push!(unitaries, specification.name)
                :hermitian in specification.flags && push!(observables, specification.name)
            else
                names, unitary, hermitian = read_operator_declaration(section)
                append!(operators, names)
                unitary && append!(unitaries, names)
                hermitian && append!(observables, names)
            end
            continue
        end
        section isa Expr && section.head === :macrocall ||
            throw(ArgumentError("@algebra expects declaration sections"))
        kind = first(section.args)
        if kind in (Symbol("@basis"), Symbol("@family"), Symbol("@eigenfamily"))
            push!(bases, read_quantum_basis(section, Symbol(String(kind)[2:end])))
        elseif kind === Symbol("@overlaps")
            length(section.args) == 5 && section.args[3] isa Symbol && section.args[4] isa Symbol ||
                throw(ArgumentError("write @overlaps target source table_or_callback"))
            push!(overlaps, Tuple(section.args[3:end]))
        elseif kind === Symbol("@derived") && length(section.args) == 3
            for definition in algebra_macro_entries!(Any[], last(section.args))
                definition isa Expr && definition.head === :(=) &&
                    length(definition.args) == 2 && first(definition.args) isa Symbol ||
                    throw(ArgumentError("@derived expects name = expression"))
                push!(derived, first(definition.args) => last(definition.args))
            end
        elseif kind === Symbol("@adjoints") && length(section.args) == 3
            for pair in algebra_macro_entries!(Any[], last(section.args))
                pair isa Expr && pair.head === :call && length(pair.args) == 3 &&
                    first(pair.args) === :(=>) ||
                    throw(ArgumentError("@adjoints expects operator => operator pairs"))
                if all(entry -> entry isa Symbol, pair.args[2:3])
                    push!(adjoints, pair.args[2] => pair.args[3])
                else
                    push!(parameterized_adjoints, pair)
                end
            end
        elseif kind === Symbol("@identity") && length(section.args) == 3
            algebra_macro_entries!(identities, last(section.args))
        elseif kind === Symbol("@order")
            order === nothing || throw(ArgumentError("an algebra can declare @order only once"))
            order = map(operator_rule_address, section.args[3:end])
            !isempty(order) && all(!isnothing, order) ||
                throw(ArgumentError("write @order with declared operator names or their adjoints"))
        elseif kind === Symbol("@trace") && length(section.args) == 3
            for definition in algebra_macro_entries!(Any[], last(section.args))
                definition isa Expr && definition.head === :(=) && length(definition.args) == 2 ||
                    throw(ArgumentError("write @trace operator = scalar"))
                lhs, rhs = definition.args
                push!(traces, :($lhs => $rhs))
            end
        elseif length(section.args) == 3
            destination = if kind === Symbol("@products")
                products
            elseif kind === Symbol("@actions")
                actions
            elseif kind === Symbol("@commutators")
                commutators
            elseif kind === Symbol("@relations")
                relations
            else
                throw(ArgumentError("unknown declaration section $kind"))
            end
            algebra_macro_entries!(destination, last(section.args))
        else
            throw(ArgumentError("invalid declaration section $kind"))
        end
    end

    basis_names = map(basis -> basis.name, bases)
    operator_family_names = map(family -> family.name, operator_families)
    derived_names = map(first, derived)
    members = (operators..., operator_family_names..., derived_names..., basis_names...)
    allunique((name, members...)) ||
        throw(ArgumentError("algebra, operator, derived, and basis names must be distinct"))
    for member in members
        member in CANONICAL_ALGEBRA_RESERVED_NAMES &&
            throw(ArgumentError("quantum algebra member $member conflicts with an algebra property"))
    end
    for family in operator_families
        any(parameter -> parameter in (name, members...), family.parameters) &&
            throw(ArgumentError("operator family argument names cannot shadow declared algebra names"))
    end
    partners = Dict{Symbol,Symbol}()
    for (op, partner) in adjoints
        op in operators && partner in operators ||
            throw(ArgumentError("adjoint pairs must name declared operators"))
        (op in unitaries || partner in unitaries) &&
            throw(ArgumentError("@unitary already supplies the operator's adjoint"))
        op !== partner && (op in observables || partner in observables) &&
            throw(ArgumentError("a self-adjoint operator must be its own adjoint"))
        (haskey(partners, op) || haskey(partners, partner)) &&
            throw(ArgumentError("an operator can have one declared adjoint partner"))
        partners[op] = partner
        partners[partner] = op
    end
    involutions = intersect(unitaries, observables)
    for op in observables
        haskey(partners, op) && continue
        partners[op] = op
        push!(adjoints, op => op)
    end
    order_entries = if order === nothing
        ()
    else
        all(entry -> first(entry) in operators, order) ||
            throw(ArgumentError("@order entries must name declared operators"))
        resolved = map(entry -> declared_operator_expression(entry, partners), order)
        allunique(resolved) || throw(ArgumentError("@order entries must be distinct"))
        resolved
    end
    for basis in bases
        any(label -> label in (name, members...), basis.labels) &&
            throw(ArgumentError("basis labels must differ from algebra, operator, and basis names"))
    end
    for basis in bases
        addressed = [declared_operator_expression(address, partners) for (_, address, _) in basis.entries]
        allunique(addressed) || throw(ArgumentError("each basis operator needs at most one action"))
        for (eigen, (op, _), _) in basis.entries
            (op in operators || eigen && op in derived_names) ||
                throw(ArgumentError("family rule names an undeclared operator $op"))
        end
    end
    for op in unitaries
        if op in involutions
            square = ((op, false), (op, false))
            matching = findall(products) do rule
                has_inverse_product((resolve_formal_adjoints(rule, partners),), square)
            end
            if isempty(matching)
                push!(products, :($op * $op => 1))
            else
                rhs = [last(products[i].args) for i in matching]
                products[first(matching)] =
                    :($(GlobalRef(@__MODULE__, :checked_involution_square))($op, $(rhs...)))
                deleteat!(products, matching[2:end])
            end
        else
            for addresses in (((op, true), (op, false)), ((op, false), (op, true)))
                has_inverse_product(products, addresses) && continue
                left, right = map(address -> declared_operator_expression(address, partners), addresses)
                push!(products, :($left * $right => 1))
            end
        end
    end

    space = gensym(:space)
    factory = gensym(:factory)
    config = gensym(:captures)
    raw_families = map(_ -> gensym(:family), bases)
    definitions = Any[]
    captures = Symbol[]
    exclusions = Set{Symbol}(members)
    if supplied isa Symbol
        supplied in exclusions && throw(ArgumentError("the supplied space name conflicts with a declared member"))
        push!(definitions, :(local $supplied = $space))
        push!(exclusions, supplied)
    end
    seen_products = Set{Tuple}()
    products = map(products) do rule
        lowered = parameterized_product_rule(rule, operator_families, exclusions, captures, seen_products)
        lowered === rule && algebra_input_names!(captures, rule, exclusions)
        return lowered
    end
    indexed_captures = Symbol[]
    seen_relations = Set{Tuple}()
    directions = Set{Tuple}()
    commutators = map(commutators) do rule
        lowered = indexed_bracket_rule(rule, operator_families, exclusions,
                                       indexed_captures, seen_relations)
        lowered === rule && algebra_input_names!(captures, rule, exclusions)
        return lowered
    end
    for declaration in relations
        kind, lowered = indexed_word_rule(declaration, operator_families, exclusions,
                                          indexed_captures, seen_relations, directions)
        push!(kind === :product ? products : commutators, lowered)
    end
    append!(captures, indexed_captures)
    for expression in (actions..., traces...)
        algebra_input_names!(captures, expression, exclusions)
    end
    seen_adjoints = Set{Symbol}()
    parameterized_adjoints = map(rule -> parameterized_adjoint_rule(
        rule, operator_families, exclusions, captures, seen_adjoints), parameterized_adjoints)
    identities = map(rule -> declared_family_identity(rule, space, exclusions, captures), identities)
    instance = gensym(:instance)
    direct_overlap_inputs = Symbol[]
    overlap_definitions = map(overlaps) do (target, source, value)
        expression = family_action_expression(value, ())
        if value isa Symbol
            algebra_input_names!(direct_overlap_inputs, value, exclusions)
        else
            algebra_input_names!(captures, expression, exclusions)
        end
        attach = GlobalRef(@__MODULE__, :attach_basis_overlaps)
        return :($instance = $attach($instance, $(QuoteNode(target)), $(QuoteNode(source)), $expression;
                                      rebuild=false))
    end
    for (basis, family) in zip(bases, raw_families)
        label_scope = union(exclusions, basis.labels)
        checks = Any[]
        schema, static_domains, index_domains = Any[], Symbol[], Symbol[]
        for (index, (label, domain)) in enumerate(zip(basis.labels, basis.domains))
            algebra_input_names!(captures, domain, label_scope)
            family_mentions_label(domain, basis.labels[index:end]) &&
                throw(ArgumentError("basis domains can depend only on earlier labels"))
            domain_binding = gensym(:domain)
            push!(index_domains, domain_binding)
            if family_mentions_label(domain, basis.labels)
                previous = basis.labels[1:index-1]
                push!(schema, basis_domain_expression(domain, previous))
                callback = Expr(:->, Expr(:tuple, previous...), domain)
                push!(definitions, :(local $domain_binding = $callback))
                check_domain = Expr(:call, domain_binding, previous...)
            else
                check_domain = domain_binding
                push!(definitions, :(local $check_domain = $domain))
                if basis.kind === :basis || basis.orthonormal
                    push!(definitions, :($(GlobalRef(@__MODULE__, :check_family_domain))($space, $check_domain)))
                end
                push!(schema, :((:value, $(GlobalRef(@__MODULE__, :basis_domain_key))($check_domain))))
                push!(static_domains, check_domain)
            end
            push!(checks, :($(GlobalRef(@__MODULE__, :check_family_label))(
                               $space, $(QuoteNode(label)), $check_domain, $label;
                               orthonormal=$(basis.kind === :basis || basis.orthonormal))))
        end
        if (basis.kind === :basis || basis.orthonormal) && length(static_domains) == length(basis.labels)
            push!(definitions, :($(GlobalRef(@__MODULE__, :check_basis_size))(
                $space, $(Expr(:tuple, static_domains...)); complete=$(basis.kind === :basis))))
        end
        label_tuple = Expr(:tuple, basis.labels...)
        check = Expr(:->, label_tuple, Expr(:block, checks...))
        constructor = GlobalRef(@__MODULE__, :DeclaredBasisFamily)
        index_names = QuoteNode(Tuple(basis.labels))
        domains = Expr(:tuple, index_domains...)
        domain_tuple = :($(GlobalRef(Core, :NamedTuple)){$index_names}($domains))
        reference = :($(GlobalRef(@__MODULE__, :BasisFamilyReference))(
                        $(QuoteNode(Base.fullname(caller))), $(QuoteNode(name)),
                        $(QuoteNode(basis.name)), $(Expr(:tuple, schema...))))
        push!(definitions, :($family = $constructor($check, $reference, $space;
                                                     kind=$(QuoteNode(basis.kind)), normalized=$(basis.normalized),
                                                     orthonormal=$(basis.orthonormal),
                                                     index_domains=$domain_tuple)))
        push!(definitions, :(local $(basis.name) = $family))
    end
    for (binding, expression) in derived
        value = resolve_formal_adjoints(expression, partners)
        algebra_input_names!(captures, value, exclusions)
        push!(definitions, :(local $binding = $value))
    end

    for (basis, family) in zip(bases, raw_families)
        rules = Any[]
        entries = copy(basis.entries)
        if length(basis.labels) == 1 && only(basis.domains) === :ℤ
            label = only(basis.labels)
            for (eigen, (op, adjoint), rhs) in basis.entries
                !eigen && op in unitaries || continue
                inverse = integer_translation(rhs, basis.name, label; inverse=true)
                inverse === nothing && continue
                if op in involutions
                    shifted = last(rhs.args)
                    unshifted = shifted === label || iszero(last(shifted.args))
                    unshifted || throw(ArgumentError("a self-adjoint unitary cannot translate an integer basis by a nonzero step"))
                elseif !adjoint && !any(entry -> entry[2] == (op, true), basis.entries)
                    push!(entries, (false, (op, true), inverse))
                end
            end
        end
        for (index, (eigen, address, rhs)) in pairs(entries)
            op = declared_operator_expression(address, partners)
            inferred = index > length(basis.entries)
            if !eigen && !address[2] && address[1] in unitaries &&
               length(basis.labels) == 1 && only(basis.domains) === :ℤ
                checked = integer_translation(rhs, basis.name, only(basis.labels))
                checked === nothing || (rhs = checked)
            end
            if eigen && rhs === nothing
                qualified = count(first, entries) > 1
                build = GlobalRef(@__MODULE__, :inferred_eigenvalue)
                callback = :($build($op, $family.reference; qualified=$qualified))
            else
                expression = family_action_expression(resolve_formal_adjoints(rhs, partners), basis_names)
                algebra_input_names!(captures, expression, union(exclusions, basis.labels))
                callback = Expr(:->, Expr(:tuple, basis.labels...), expression)
            end
            rule = :(($op, $callback, $eigen))
            if inferred
                domain = only(basis.domains)
                integers = GlobalRef(@__MODULE__, :ℤ)
                push!(rules, Expr(:..., :(($domain === $integers) ? ($rule,) : ())))
            else
                push!(rules, rule)
            end
        end
        seen_actions = Set{Tuple}()
        for (lhs, rhs) in basis.parameterized_entries
            expression = family_action_expression(resolve_formal_adjoints(rhs, partners), basis_names)
            push!(rules, parameterized_basis_rule(lhs, expression, operator_families, basis,
                                                 exclusions, captures, seen_actions))
        end
        family_actions = Expr(:tuple, rules...)
        rule_call = :($(GlobalRef(@__MODULE__, :basis_rules))($space, $family, $family_actions))
        push!(actions, Expr(:..., rule_call))
    end

    initial_space = supplied === nothing ?
        :($(GlobalRef(@__MODULE__, :HilbertSpace))($(QuoteNode(name)))) : supplied
    operator_definitions = Any[]
    for op in operators
        properties = op in unitaries ? :($(GlobalRef(@__MODULE__, :Unitary))(),) : :()
        constructor = GlobalRef(@__MODULE__, op in observables ? :observable : :operator)
        push!(operator_definitions, :(local $op = $constructor($(QuoteNode(op)), $space; properties=$properties)))
    end
    for family in operator_families
        constructor = GlobalRef(@__MODULE__, :DeclaredOperatorFamily)
        namespace = QuoteNode(Base.fullname(caller))
        binding = family.name
        check = if any(!isnothing, family.domains)
            domains = map(family.domains) do domain
                domain === nothing && return nothing
                expression = something(domain)
                algebra_input_names!(captures, expression, exclusions)
                validate = GlobalRef(@__MODULE__, :checked_operator_index_domain)
                return :($validate($expression))
            end
            :($(GlobalRef(@__MODULE__, :OperatorIndexCheck))($(Expr(:tuple, domains...))))
        else
            GlobalRef(Base, :identity)
        end
        push!(operator_definitions,
              :(local $binding = $constructor($namespace, $(QuoteNode(name)), $(QuoteNode(binding)),
                                              $(QuoteNode(family.parameters)), $space, $(QuoteNode(Tuple(family.flags)));
                                              check_indices=$check)))
    end
    overlap_only_inputs = Set(setdiff(direct_overlap_inputs, captures))
    captures = unique((captures..., direct_overlap_inputs...))
    capture_definitions = [:(local $entry = $(GlobalRef(Core, :getfield))($config, $(QuoteNode(entry))))
                           for entry in captures]
    constructor = GlobalRef(@__MODULE__, :QAlgebra)
    adjoint_pairs = Expr(:tuple, [:($op => $partner) for (op, partner) in adjoints]...,
                         parameterized_adjoints...)
    operator_members = quantum_member_tuple(operators, operators)
    family_members = quantum_member_tuple(basis_names, raw_families)
    operator_family_members = quantum_member_tuple(operator_family_names, operator_family_names)
    derived_members = quantum_member_tuple(derived_names, derived_names)
    body = quote
        $(capture_definitions...)
        $(operator_definitions...)
        $(definitions...)
        local $instance = $constructor($space;
                         products=$(Expr(:tuple, map(expr -> resolve_formal_adjoints(expr, partners), products)...)),
                         actions=$(Expr(:tuple, map(expr -> resolve_formal_adjoints(expr, partners), actions)...)),
                         commutators=$(Expr(:tuple, map(expr -> resolve_formal_adjoints(expr, partners), commutators)...)),
                         traces=$(Expr(:tuple, map(expr -> resolve_formal_adjoints(expr, partners), traces)...)),
                         adjoints=$adjoint_pairs, identities=$(Expr(:tuple, identities...)),
                         order=$(Expr(:tuple, order_entries...)),
                         operators=$operator_members, operator_families=$operator_family_members,
                         families=$family_members, derived=$derived_members, factory=$factory)
        $(overlap_definitions...)
        $instance
    end
    builder = Expr(:->, Expr(:tuple, space, factory, config), body)
    initial = gensym(:initial_space)
    defaults = gensym(:defaults)
    specification = gensym(:declaration)
    default_inputs = map(captures) do input
        if input in indexed_captures
            checked = GlobalRef(@__MODULE__, :checked_indexed_relation_capture)
            return :($checked(() -> $input, $(QuoteNode(input))))
        end
        input in overlap_only_inputs || return input
        return :($(GlobalRef(@__MODULE__, :freeze_overlap_capture))($input))
    end
    initial_body = quote
        $defaults = $(quantum_member_tuple(captures, default_inputs))
        $(GlobalRef(Base, :foreach))($(GlobalRef(@__MODULE__, :check_quantum_factory_capture)), $defaults)
        $specification = $(GlobalRef(@__MODULE__, :QuantumDeclarationFactory))($builder, $defaults)
        $(GlobalRef(@__MODULE__, :build_quantum_declaration))($(GlobalRef(@__MODULE__, :CanonicalQuantumMechanics)), $specification, $initial)
    end
    bindings = Expr(:block, :($initial = $initial_space))
    return esc(Expr(:(=), name, Expr(:let, bindings, initial_body)))
end

quantum_member_tuple(names, expressions) =
    Expr(:call, Expr(:curly, GlobalRef(Core, :NamedTuple), QuoteNode(Tuple(names))),
         Expr(:tuple, expressions...))
