const INDEXED_RELATION_SCALAR_FUNCTIONS = (:+, :-, :*, :/, ://, :^, :abs, :sqrt, :sin, :cos,
                                           :exp, :real, :imag, :conj, :delta, :adjoint,
                                           :commutator, :anticommutator)

function indexed_relation_comparison(operation)
    operation in (:(==), :(!=), :<, :(<=), :>, :(>=)) && return operation
    operation === :≠ && return :(!=)
    operation === :≤ && return :(<=)
    operation === :≥ && return :(>=)
    return nothing
end

function indexed_relation_clause(expression)
    if expression isa Expr && expression.head === :macrocall &&
       first(expression.args) === Symbol("@when")
        length(expression.args) == 4 ||
            throw(ArgumentError("write @when (index comparison) relation"))
        return expression.args[3], expression.args[4]
    end
    return nothing, expression
end

function indexed_relation_word(expression)
    if expression isa Expr && expression.head === :call && first(expression.args) === :*
        return Tuple(Iterators.flatten(indexed_relation_word(term) for term in expression.args[2:end]))
    end
    return (expression,)
end

function indexed_relation_patterns(word, families)
    isempty(word) && throw(ArgumentError("an indexed relation needs a nonempty operator word"))
    return map(word) do operand
        pattern = operator_family_pattern(operand, families)
        pattern === nothing &&
            throw(ArgumentError("indexed relation words must consist of declared operator family patterns"))
        return pattern
    end
end

indexed_pattern_arguments(patterns) =
    Set{Symbol}(index for pattern in patterns for index in pattern.indices if index isa Symbol)

function validate_indexed_guard_operand(operand, local_names)
    operand isa Number && !(operand isa Bool) && return nothing
    if operand isa Symbol && !(operand in local_names)
        return nothing
    end
    operand isa Expr && operand.head === :call || throw(ArgumentError(
        "indexed guards use scalar index arithmetic on either side of a comparison"))
    operation, arguments = first(operand.args), operand.args[2:end]
    arity = length(arguments)
    valid = operation === :abs ? arity == 1 :
            operation in (:/, ://, :^) ? arity == 2 :
            operation === :- ? arity in (1, 2) :
            operation in (:+, :*) && arity >= 2
    valid || throw(ArgumentError("unsupported arithmetic in indexed relation guard"))
    foreach(argument -> validate_indexed_guard_operand(argument, local_names), arguments)
    return nothing
end

function validate_indexed_relation_rhs(expression, families)
    if expression isa Symbol
        any(family -> family.name === expression, families) &&
            throw(ArgumentError("operator family $expression needs its declared arguments"))
        return nothing
    end
    expression isa Number && return nothing
    expression isa Expr || throw(ArgumentError("indexed relation right sides require a scalar or operator expression"))
    if expression.head === Symbol("'") && length(expression.args) == 1
        return validate_indexed_relation_rhs(only(expression.args), families)
    end
    expression.head === :call || throw(ArgumentError("unsupported expression in indexed relation right side"))
    operation = first(expression.args)
    family = findfirst(declaration -> declaration.name === operation, families)
    if family !== nothing
        length(expression.args) == length(families[family].parameters) + 1 ||
            throw(ArgumentError("wrong number of arguments for operator family $operation"))
    elseif !(operation in INDEXED_RELATION_SCALAR_FUNCTIONS)
        throw(ArgumentError("unsupported function $operation in indexed relation right side"))
    end
    foreach(argument -> validate_indexed_relation_rhs(argument, families), expression.args[2:end])
    return nothing
end

function indexed_guard_code(guard, patterns, local_names, captures)
    guard === nothing && return nothing
    guard isa Expr && guard.head === :call && length(guard.args) == 3 ||
        throw(ArgumentError("an indexed relation guard requires one binary comparison"))
    comparison, left, right = guard.args
    canonical = indexed_relation_comparison(comparison)
    canonical === nothing && throw(ArgumentError("unsupported indexed relation comparison $comparison"))
    validate_indexed_guard_operand(left, local_names)
    validate_indexed_guard_operand(right, local_names)
    exclusions = union(local_names, INDEXED_RELATION_SCALAR_FUNCTIONS)
    a = operator_family_callback(patterns, left, (), exclusions, captures)
    b = operator_family_callback(patterns, right, (), exclusions, captures)
    denominators = indexed_denominator_code((left, right), patterns, exclusions, captures)
    return :( (; comparison=$(QuoteNode(canonical)), left=$a, right=$b, denominators=$denominators) )
end

function indexed_rule_key(expression, slots)
    expression isa Symbol && haskey(slots, expression) && return (:argument, slots[expression])
    expression isa Expr || return expression
    return (expression.head, Tuple(indexed_rule_key(arg, slots) for arg in expression.args))
end

function indexed_guard_key(guard, patterns)
    guard === nothing && return nothing
    slots = Dict{Symbol,Int}()
    for pattern in patterns, index in pattern.indices
        index isa Symbol || continue
        get!(slots, index) do
            length(slots) + 1
        end
    end
    comparison, left, right = guard.args
    return (indexed_relation_comparison(comparison),
            indexed_rule_key(left, slots), indexed_rule_key(right, slots))
end

# Keep scalar arithmetic in a rule's RHS symbolic until indexed binding
# validates its premises. Generic Point arithmetic realizes linear maps.
indexed_rhs_scalar(value) = value isa Union{Number,ScalarQuotient}
indexed_rhs_scalar(value::Point) = is_scalar_field(value.space)

function indexed_rhs_binary(operation, left, right)
    if (left isa Point || right isa Point) && indexed_rhs_scalar(left) && indexed_rhs_scalar(right)
        return Point(operation, (left, right), ComplexField(), ())
    end
    return operation(left, right)
end

function indexed_rhs_negative(value)
    value isa Point && indexed_rhs_scalar(value) && return Point(-, (value,), ComplexField(), ())
    return -value
end

indexed_rhs_arithmetic(operation, left, right, rest...) =
    foldl((a, b) -> indexed_rhs_binary(operation, a, b), rest;
          init=indexed_rhs_binary(operation, left, right))
indexed_rhs_arithmetic(::typeof(+), value) = value
indexed_rhs_arithmetic(::typeof(-), value) = indexed_rhs_negative(value)
indexed_rhs_arithmetic(::typeof(-), left, right) =
    indexed_rhs_binary(+, left, indexed_rhs_negative(right))

function indexed_rhs_expression(expression)
    expression isa Expr || return expression
    arguments = map(indexed_rhs_expression, expression.args)
    if expression.head === :call && first(arguments) in (:+, :-, :*)
        return Expr(:call, GlobalRef(@__MODULE__, :indexed_rhs_arithmetic), arguments...)
    end
    return Expr(expression.head, arguments...)
end

function collect_indexed_denominators!(checks, expression)
    expression isa Expr || return checks
    foreach(argument -> collect_indexed_denominators!(checks, argument), expression.args)
    expression.head === :call && length(expression.args) == 3 || return checks
    operation, left, right = expression.args
    if operation in (:/, ://)
        push!(checks, (right, nothing))
    elseif operation === :^ && !(right isa Real && right >= 0)
        push!(checks, (left, right))
    end
    return checks
end

function indexed_denominator_code(expressions, patterns, exclusions, captures)
    requirements = Tuple{Any,Any}[]
    foreach(expression -> collect_indexed_denominators!(requirements, expression), expressions)
    callback(expression) =
        operator_family_callback(patterns, family_action_expression(indexed_rhs_expression(expression), ()),
                                 (), exclusions, captures)
    return Expr(:tuple, map(requirements) do (operand, power)
        denominator = callback(operand)
        exponent = power === nothing ? nothing : callback(power)
        :( (; denominator=$denominator, exponent=$exponent) )
    end...)
end

function indexed_rule_code(kind, left, right, rhs, guard, condition,
                           local_names, captures, seen)
    patterns = right === nothing ? left : (left..., right...)
    rhs_inputs = kind === :equality ? left : patterns
    key = (kind, length(left), operator_family_pattern_key(patterns), indexed_guard_key(guard, rhs_inputs))
    key in seen && throw(ArgumentError("duplicate indexed $kind relation"))
    push!(seen, key)
    if kind === :equality
        reverse_key = (kind, length(right), operator_family_pattern_key((right..., left...)),
                       indexed_guard_key(guard, right))
        reverse_key in seen && reverse_key != key &&
            throw(ArgumentError("duplicate indexed equality relation"))
        push!(seen, reverse_key)
    end
    exclusions = union(local_names, INDEXED_RELATION_SCALAR_FUNCTIONS)
    build = operator_family_callback(rhs_inputs, family_action_expression(indexed_rhs_expression(rhs), ()),
                                     (), exclusions, captures)
    denominators = indexed_denominator_code((rhs,), rhs_inputs, exclusions, captures)
    encode(word) = Expr(:tuple, map(operator_family_pattern_expr, word)...)
    operands = right === nothing ? encode(left) : Expr(:tuple, encode(left), encode(right))
    constructor = GlobalRef(@__MODULE__, :IndexedQuantumRelation)
    return :($constructor($(QuoteNode(kind)), $operands, $build, $condition, $denominators,
                          $(indexed_relation_preview(guard, rhs))))
end

function indexed_bracket_rule(declaration, families, local_names, captures, seen)
    guard, rule = indexed_relation_clause(declaration)
    if !(rule isa Expr && rule.head === :call && length(rule.args) == 3 &&
         first(rule.args) === :(=>))
        guard === nothing && return declaration
        throw(ArgumentError("a guarded indexed bracket requires a => rule"))
    end
    lhs, rhs = rule.args[2:3]
    if lhs isa Expr && lhs.head === :vect
        kind, operands = :commutator, lhs.args
    elseif lhs isa Expr && lhs.head === :call && first(lhs.args) in (:commutator, :anticommutator)
        kind, operands = first(lhs.args), lhs.args[2:end]
    else
        guard === nothing && return declaration
        throw(ArgumentError("a guarded indexed bracket needs two operator operands"))
    end
    word = Tuple(Iterators.flatten(indexed_relation_word(operand) for operand in operands))
    applications = map(word) do operand
        application = operator_family_application(operand)
        application !== nothing && any(family -> family.name === application.name, families) ?
            application : nothing
    end
    if guard === nothing
        all(isnothing, applications) && return declaration
        if kind === :commutator
            binds_indices = any(application -> application !== nothing &&
                                any(index -> index isa Symbol, application.indices), applications)
            mixed = any(word) do operand
                address = operator_rule_address(operand)
                address !== nothing && first(address) in local_names
            end
            # Fixed commutators can call families and capture scalar arguments.
            (!binds_indices || mixed) && return declaration
        end
    end
    length(operands) == 2 || throw(ArgumentError("an indexed bracket needs two operator operands"))
    left_word, right_word = map(indexed_relation_word, operands)
    left, right = indexed_relation_patterns(left_word, families), indexed_relation_patterns(right_word, families)
    validate_indexed_relation_rhs(rhs, families)
    condition = indexed_guard_code(guard, (left..., right...), local_names, captures)
    return indexed_rule_code(kind, left, right, rhs, guard, condition, local_names, captures, seen)
end

function checked_indexed_relation_capture(read, name)
    value = try
        read()
    catch error
        error isa UndefVarError || rethrow()
        throw(ArgumentError("unbound indexed relation name $name"))
    end
    value isa ScalarValue || throw(ArgumentError("indexed relation capture $name must be a scalar"))
    return value
end

function indexed_relation_preview(guard, rhs)
    written(expression) = sprint(Base.show_unquoted, expression)
    return guard === nothing ? written(rhs) : written(rhs) * " if " * written(guard)
end

function indexed_word_rule(declaration, families, local_names, captures, seen, directions)
    guard, rule = indexed_relation_clause(declaration)
    rule isa Expr && rule.head === :call && length(rule.args) == 3 &&
        first(rule.args) in (:(==), :(=>)) ||
        throw(ArgumentError("indexed word relations use == or =>"))
    operation, lhs, rhs = rule.args
    left = indexed_relation_patterns(indexed_relation_word(lhs), families)
    kind = operation === :(==) ? :equality : :product
    validate_indexed_relation_rhs(rhs, families)
    condition = indexed_guard_code(guard, left, local_names, captures)
    right = if kind === :equality
        word = indexed_relation_patterns(indexed_relation_word(rhs), families)
        indexed_pattern_arguments(left) == indexed_pattern_arguments(word) ||
            throw(ArgumentError("both sides of an indexed equality must bind the same indices"))
        word
    else
        length(left) >= 2 ||
            throw(ArgumentError("an indexed directed product requires at least two factors on the left"))
        word = map(indexed_relation_word(rhs)) do operand
            application = operator_family_application(operand)
            application !== nothing && all(index -> index isa Union{Symbol,Number}, application.indices) ||
                return nothing
            return operator_family_pattern(operand, families)
        end
        if !isempty(word) && all(pattern -> pattern !== nothing, word) &&
           indexed_pattern_arguments(left) == indexed_pattern_arguments(word)
            signature = indexed_direction_key(left, word, guard)
            reverse = indexed_direction_key(word, left, guard)
            reverse in directions && throw(ArgumentError("opposite indexed directed word relations"))
            push!(directions, signature)
        end
        nothing
    end
    return kind, indexed_rule_code(kind, left, right, rhs, guard, condition,
                                   local_names, captures, seen)
end

function indexed_direction_key(left, right, guard)
    patterns = (left..., right...)
    return (length(left), operator_family_pattern_key(patterns), indexed_guard_key(guard, left))
end
