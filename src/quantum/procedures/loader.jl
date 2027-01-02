# These bindings were implicit before held evolution operations were added.
# Keep the list for validating the first-use order in older YAML files.
const PROCEDURE_LEGACY_BUILTINS = Dict{Symbol,Any}(
    :+ => +, :- => -, :* => *, :/ => /, :// => //, :^ => ^, :(=>) => (=>),
    :im => im, :π => π, :pi => π, :nothing => nothing, :Dict => Dict,
    :sqrt => sqrt, :sin => sin, :cos => cos, :exp => exp, :conj => conj,
    :adjoint => adjoint, :identity => identity, :Relations => Relations,
    :substitute => substitute, :parameterize => parameterize,
    :simplify => simplify, :expand => expand, :power_series => power_series,
    :keep_only => keep_only, :set_zero => set_zero, :order_operators => order_operators,
    :collect_coefficients => collect_coefficients, :coefficient => coefficient,
    :collect_like_coefficients => collect_like_coefficients,
    :factor_left => factor_left, :factor_right => factor_right,
    :commutator => commutator, :anticommutator => anticommutator,
    :transform => transform, :frame_transform => frame_transform,
    :lie_transform => lie_transform, :rotating_frame => rotating_frame, :rwa => rwa,
)

# These are the only implicit bindings in the current stored declaration.
# Source files never provide a module, a callable object or a path to a Julia binding.
const PROCEDURE_PRE_QEYE_BUILTINS = merge(PROCEDURE_LEGACY_BUILTINS, Dict{Symbol,Any}(
    :propagator => propagator, :dyson => dyson, :magnus => magnus, :fer => fer,
    :commutator_free => commutator_free,
    :factor_integrals => factor_integrals, :evaluate_integrals => evaluate_integrals,
))
const PROCEDURE_BUILTINS = merge(PROCEDURE_PRE_QEYE_BUILTINS, Dict{Symbol,Any}(
    :qidentity => qidentity, :qeye => qidentity,
))

# The first pass checks the entire grammar and resolves names. Only the
# second pass has a value environment and can invoke trusted functions.
struct ProcedureInputs
    locals::Set{Symbol}
    required::Vector{Symbol}
    builtins::Dict{Symbol,Any}
end

const PROCEDURE_TREE_LIMIT = 16384

struct StoredProcedureValues
    values::Dict{Symbol,Any}
    locals::Set{Symbol}
    owned::Set{Symbol}
    parent::Union{Nothing,StoredProcedureValues}
    remaining::Base.RefValue{Int}
    exports::IdDict{Expr,Vector{Symbol}}
    record_names::Union{Nothing,Vector{Symbol}}
end

function nested_procedure_values(scope::StoredProcedureValues, entry)
    names = scope.exports[entry]
    record_names = scope.record_names === nothing ? names : intersect(names, scope.record_names)
    return StoredProcedureValues(Dict{Symbol,Any}(), Set{Symbol}(), Set{Symbol}(), scope, scope.remaining,
                                 scope.exports, record_names)
end

function charge_procedure_work!(scope::StoredProcedureValues, amount=1)
    0 <= amount <= scope.remaining[] ||
        throw(ArgumentError("stored procedure exceeds its work limit of $PROCEDURE_TREE_LIMIT"))
    scope.remaining[] -= amount
end

function check_procedure_data(node, remaining=Ref(PROCEDURE_TREE_LIMIT), depth=0)
    (remaining[] -= 1) >= 0 && depth <= 96 ||
        throw(ArgumentError("procedure tree exceeds the size or nesting limit"))
    if node isa Expr
        if node.head === :macrocall
            length(node.args) >= 2 && (node.args[2] === nothing || node.args[2] isa LineNumberNode) ||
                throw(ArgumentError("invalid procedure macro location"))
        end
        for child in node.args
            check_procedure_data(child, remaining, depth + 1)
        end
    elseif !(node isa Union{Symbol,LineNumberNode,Nothing,Bool,Int,Float64,String} ||
             (node isa QuoteNode && node.value isa Symbol))
        throw(ArgumentError("unsupported literal in procedure declaration"))
    end
end

function stored_name(scope::ProcedureInputs, name; operation=false)
    name isa Symbol && (procedure_identifier(name) || haskey(scope.builtins, name)) ||
        throw(ArgumentError("stored procedures require simple names for calls and variables"))
    operation && name in (:setindex!, :eval, :include) &&
        throw(ArgumentError("$name is unavailable in stored procedure calls"))
    if name in scope.locals
        operation && throw(ArgumentError("a stored call must name a registered operation"))
    elseif !haskey(scope.builtins, name) && !(name in scope.required)
        push!(scope.required, name)
    end
    return nothing
end

function stored_name(scope::StoredProcedureValues, name; operation=false)
    haskey(scope.values, name) && return scope.values[name]
    scope.parent === nothing && return PROCEDURE_BUILTINS[name]
    return stored_name(scope.parent, name; operation)
end

function stored_local_owner(scope::StoredProcedureValues, name)
    name in scope.locals && return scope
    scope.parent === nothing && return nothing
    return stored_local_owner(scope.parent, name)
end

function stored_arguments(scope, args; keywords=false)
    positional = Any[]
    named = Pair{Symbol,Any}[]
    for arg in args
        if keywords && (Meta.isexpr(arg, :kw, 2) || Meta.isexpr(arg, :(=), 2))
            name, value = arg.args
            procedure_identifier(name) && !any(p -> first(p) === name, named) ||
                throw(ArgumentError("invalid or duplicate procedure keyword"))
            push!(named, name => stored_value(scope, value))
        elseif Meta.isexpr(arg, :..., 1)
            values = stored_value(scope, only(arg.args))
            scope isa ProcedureInputs && continue
            values isa Union{Tuple,Vector} && length(values) + length(positional) <= PROCEDURE_TREE_LIMIT ||
                throw(ArgumentError("procedure splats require a finite tuple or vector within the size limit"))
            charge_procedure_work!(scope, length(values))
            append!(positional, values)
        else
            push!(positional, stored_value(scope, arg))
        end
    end
    return positional, named
end

function stored_call(scope, name, args; step=false)
    operation = stored_name(scope, name; operation=true)
    if !isempty(args) && Meta.isexpr(first(args), :parameters)
        kws = first(args).args
        all(x -> Meta.isexpr(x, :kw, 2), kws) ||
            throw(ArgumentError("expected explicit keyword arguments in procedure call"))
        args = vcat(args[2:end], kws)
    end
    positional, named = stored_arguments(scope, args; keywords=true)
    scope isa ProcedureInputs && return nothing
    step && return procedure_step(operation, positional...; named...)
    return operation(positional...; named...)
end

function stored_value(scope, x)
    x isa Symbol && return stored_name(scope, x)
    x isa QuoteNode && return x.value
    x isa Expr || return x
    if x.head === :call && !isempty(x.args)
        return stored_call(scope, first(x.args), x.args[2:end])
    elseif x.head === :tuple || x.head === :vect
        items, _ = stored_arguments(scope, x.args)
        scope isa ProcedureInputs && return nothing
        return x.head === :tuple ? Tuple(items) : Base.vect(items...)
    elseif Meta.isexpr(x, Symbol("'"), 1)
        value = stored_value(scope, only(x.args))
        return scope isa ProcedureInputs ? nothing : adjoint(value)
    elseif Meta.isexpr(x, :., 2)
        field = last(x.args)
        field isa QuoteNode && procedure_identifier(field.value) && !startswith(string(field.value), "_") ||
            throw(ArgumentError("expected a public member name"))
        value = stored_value(scope, first(x.args))
        scope isa ProcedureInputs && return nothing
        value isa Union{QAlgebra,NamedTuple} && field.value in propertynames(value) ||
            throw(ArgumentError("unknown algebra or named tuple member $(field.value)"))
        return getproperty(value, field.value)
    elseif Meta.isexpr(x, :ref, 2)
        value, index = map(a -> stored_value(scope, a), x.args)
        scope isa ProcedureInputs && return nothing
        value isa Union{Tuple,NamedTuple,Vector,Dict} ||
            throw(ArgumentError("only tuples, vectors and dictionaries can be indexed"))
        return value[index]
    end
    throw(ArgumentError("unsupported stored procedure expression: $(x.head)"))
end

function stored_inline_step(scope::ProcedureInputs, name, body)
    nested = ProcedureInputs(union(scope.locals, (name,)), scope.required, scope.builtins)
    stored_value(nested, body)
    return nothing
end

function stored_inline_step(scope::StoredProcedureValues, name, body)
    bindings = Dict{Symbol,Any}()
    environment = scope
    while environment !== nothing
        for (key, value) in environment.values
            haskey(bindings, key) && continue
            charge_procedure_work!(scope)
            bindings[key] = value
        end
        environment = environment.parent
    end
    captured = StoredProcedureValues(bindings, Set{Symbol}(), Set{Symbol}(), nothing,
                                     Ref(PROCEDURE_TREE_LIMIT), scope.exports, nothing)
    function inline_step(current)
        local_scope = StoredProcedureValues(Dict{Symbol,Any}(name => current), Set((name,)), Set{Symbol}(),
                                            captured, Ref(PROCEDURE_TREE_LIMIT), captured.exports, nothing)
        return stored_value(local_scope, body)
    end
    return procedure_step(inline_step)
end

function stored_assignment!(scope, algebras, lhs, rhs)
    names = Meta.isexpr(lhs, :tuple) ? lhs.args : (lhs,)
    !isempty(names) && all(procedure_identifier, names) && allunique(names) ||
        throw(ArgumentError("expected distinct local procedure names"))
    value = stored_value(scope, rhs)
    if scope isa ProcedureInputs
        union!(scope.locals, names)
        return algebras
    end
    values = lhs isa Symbol ? (value,) : value
    values isa Union{Tuple,Vector} && length(values) == length(names) ||
        throw(ArgumentError("procedure assignment requires one value per local name"))
    creates_dict = lhs isa Symbol && Meta.isexpr(rhs, :call) && !isempty(rhs.args) &&
                   first(rhs.args) === :Dict
    for (name, part) in zip(names, values)
        owner = stored_local_owner(scope, name)
        owner === nothing && (owner = scope)
        owner.values[name] = part
        push!(owner.locals, name)
        if creates_dict
            push!(owner.owned, name)
        else
            delete!(owner.owned, name)
        end
        if scope.record_names === nothing || name in scope.record_names
            algebras = procedure_algebra(algebras, name, part)
        end
    end
    return algebras
end

function stored_iterator(scope, expression)
    if Meta.isexpr(expression, :call) && !isempty(expression.args)
        name, args... = expression.args
        if name === :(:) && length(args) in (2, 3)
            bounds = map(arg -> stored_value(scope, arg), args)
            scope isa ProcedureInputs && return nothing
            all(value -> value isa Integer && !(value isa Bool) &&
                         typemin(Int) <= value <= typemax(Int), bounds) ||
                throw(ArgumentError("stored ranges require concrete integer bounds and stride"))
            start, stop = Int(first(bounds)), Int(last(bounds))
            stride = length(bounds) == 3 ? Int(bounds[2]) : 1
            iszero(stride) && throw(ArgumentError("stored ranges require a nonzero stride"))
            count = max(0, fld(big(stop) - start, stride) + 1)
            charge_procedure_work!(scope, count)
            return range(start; step=stride, length=Int(count))
        elseif name === :eachindex && !isempty(args)
            collections = map(arg -> stored_value(scope, arg), args)
            scope isa ProcedureInputs && return nothing
            all(value -> value isa Union{Tuple,Vector}, collections) ||
                throw(ArgumentError("stored eachindex requires tuples or vectors"))
            count = length(first(collections))
            all(value -> length(value) == count, collections) ||
                throw(ArgumentError("stored eachindex collections must have matching lengths"))
            charge_procedure_work!(scope, count)
            return Base.OneTo(count)
        end
        throw(ArgumentError("stored loops require an integer range, eachindex, tuple, or vector"))
    end
    collection = stored_value(scope, expression)
    scope isa ProcedureInputs && return nothing
    collection isa Union{Tuple,Vector} ||
        throw(ArgumentError("stored loops require an integer range, eachindex, tuple, or vector"))
    charge_procedure_work!(scope, length(collection))
    return collection
end

const PROCEDURE_COMPARISONS = Dict(:< => (<), :<= => (<=), :> => (>), :>= => (>=),
                                   :(==) => (==), :(!=) => (!=), :(===) => (===), :(!==) => (!==))

function stored_condition(scope, expression)
    if expression isa Expr && expression.head in (:&&, :||) && length(expression.args) == 2
        lhs, rhs = expression.args
        value = stored_condition(scope, lhs)
        if scope isa ProcedureInputs
            stored_condition(scope, rhs)
            return nothing
        end
        return expression.head === :&& ? value && stored_condition(scope, rhs) :
                                          value || stored_condition(scope, rhs)
    elseif Meta.isexpr(expression, :call, 2) && first(expression.args) === :!
        value = stored_condition(scope, last(expression.args))
        return scope isa ProcedureInputs ? nothing : !value
    end
    result = if Meta.isexpr(expression, :call, 3) && first(expression.args) isa Symbol &&
                haskey(PROCEDURE_COMPARISONS, first(expression.args))
        op, lhs, rhs = expression.args
        left, right = stored_value(scope, lhs), stored_value(scope, rhs)
        scope isa ProcedureInputs && return nothing
        PROCEDURE_COMPARISONS[op](left, right)
    else
        stored_value(scope, expression)
    end
    scope isa ProcedureInputs && return nothing
    result isa Bool || throw(ArgumentError("stored procedure conditions must return Bool"))
    return result
end

function stored_visit!(scope, steps, algebras, entries, path=())
    for (index, entry) in enumerate(entries)
        here = (path..., index)
        if scope isa ProcedureInputs
            try
                algebras = stored_statement!(scope, steps, algebras, entry, here)
            catch error
                error isa ArgumentError || rethrow()
                # The innermost failing statement already carries its path.
                startswith(error.msg, "stored statement ") && rethrow()
                throw(ArgumentError("stored statement $(join(here, '.')): $(error.msg)"))
            end
        else
            algebras = stored_statement!(scope, steps, algebras, entry, here)
        end
    end
    return algebras
end

function stored_statement!(scope, steps, algebras, entry, path)
    scope isa StoredProcedureValues && charge_procedure_work!(scope)
    kind = procedure_statement(entry)
    if kind === :assign
        return stored_assignment!(scope, algebras, entry.args...)
    elseif kind === :set
        (target, key), rhs = first(entry.args).args, last(entry.args)
        dictionary = stored_name(scope, target)
        if scope isa StoredProcedureValues
            owner = stored_local_owner(scope, target)
            owner !== nothing && target in owner.owned && dictionary isa Dict ||
                throw(ArgumentError("stored dictionary writes require a local Dict"))
        end
        index, value = stored_value(scope, key), stored_value(scope, rhs)
        if scope isa StoredProcedureValues
            dictionary[index] = value
        end
    elseif kind === :step
        inline = procedure_inline_step(entry)
        step = inline === nothing ? stored_call(scope, entry.args[3], entry.args[4:end]; step=true) :
               stored_inline_step(scope, inline...)
        if scope isa StoredProcedureValues
            charge_procedure_work!(scope)
            for argument in Iterators.flatten((step.args, values(step.kwargs)))
                argument isa Union{AbstractDict,Tuple,Vector} || continue
                charge_procedure_work!(scope, length(argument))
            end
            emit_procedure_step!(steps, step)
        end
    elseif kind === :loop
        (name, expression), body = first(entry.args).args, last(entry.args)
        iterator = stored_iterator(scope, expression)
        entries = procedure_entries(body)
        if scope isa ProcedureInputs
            nested = ProcedureInputs(union(scope.locals, (name,)), scope.required, scope.builtins)
            stored_visit!(nested, steps, algebras, entries, path)
        else
            for value in iterator
                nested = nested_procedure_values(scope, entry)
                nested.values[name] = value
                push!(nested.locals, name)
                algebras = stored_visit!(nested, steps, algebras, entries, path)
            end
        end
    elseif kind === :branch
        branch = stored_condition(scope, procedure_condition(entry))
        then_entries = procedure_scope_entries(entry.args[2])
        else_entries = length(entry.args) == 3 ? procedure_scope_entries(entry.args[3]) : ()
        if scope isa ProcedureInputs
            yes = ProcedureInputs(copy(scope.locals), scope.required, scope.builtins)
            no = ProcedureInputs(copy(scope.locals), scope.required, scope.builtins)
            stored_visit!(yes, steps, algebras, then_entries, (path..., :then))
            stored_visit!(no, steps, algebras, else_entries, (path..., :else))
            union!(scope.locals, intersect(yes.locals, no.locals))
        else
            selected = branch ? then_entries : else_entries
            nested = nested_procedure_values(scope, entry)
            algebras = stored_visit!(nested, steps, algebras, selected, path)
            for name in scope.exports[entry]
                haskey(nested.values, name) || continue
                push!(scope.locals, name)
                scope.values[name] = nested.values[name]
                name in nested.owned && push!(scope.owned, name)
            end
        end
    end
    return algebras
end

function stored_body(scope::ProcedureInputs, tree)
    stored_visit!(scope, nothing, (;), procedure_entries(last(tree.args)))
    return scope.required
end

function stored_body(scope::StoredProcedureValues, tree)
    steps = ProcedureStep[]
    algebras = stored_visit!(scope, steps, (;), procedure_entries(last(tree.args)))
    return finish_procedure(steps, algebras, tree)
end

function checked_procedure(tree; builtins=PROCEDURE_BUILTINS)
    check_procedure_data(tree)
    tree = procedure_syntax(tree)
    tree.head === :macrocall && length(tree.args) in (3, 4) &&
        first(tree.args) === Symbol("@procedure") && Meta.isexpr(last(tree.args), :block) ||
        throw(ArgumentError("expected an @procedure declaration"))
    parameters = length(tree.args) == 3 ? () : last(procedure_signature(tree.args[3]))
    exports = IdDict{Expr,Vector{Symbol}}()
    validate_procedure_body(last(tree.args), parameters; exports)
    scope = ProcedureInputs(Set{Symbol}(parameters), Symbol[], builtins)
    required = stored_body(scope, tree)
    return (; tree, parameters, required, exports)
end

"""
    procedure_bindings(procedure_or_tree)

Validate the stored syntax and list external names in order of first use.
Local assignments and algebra arguments require no external binding.
"""
procedure_bindings(tree::Expr) = checked_procedure(tree).required
procedure_bindings(p::StoredProcedure) = procedure_bindings(p.tree)

"""
    load_procedure(tree::Expr; bindings=(;))

Rebuild a callable from a restricted procedure declaration. Supply external
values by name in a named tuple or symbol-keyed dictionary. Only pass trusted
objects and functions, since the declaration can invoke them. No caller or
module globals are searched. Algebra arguments are supplied at call time.

As in `test/fixtures/procedures/transmon_procedure.yaml`, use local
assignments, `@step`, direct named calls, arithmetic, adjoints, public
algebra members, tuples, vectors, dictionaries, indexing, explicit keywords
and argument splats.
Use `for` over bounded integer ranges, tuples, vectors or `eachindex` of
matching tuples and vectors. Conditions must return `Bool`. Assign dictionary
entries through a local name initialized with `Dict(...)`. An inline step
has one named argument for the current expression and a single body expression.
The full recipe is validated before construction, and a work limit bounds expansion.
Computed call targets, module-qualified calls and other macros are rejected.
"""
function load_procedure(tree::Expr; bindings=(;))
    spec = checked_procedure(tree)
    bindings isa Union{NamedTuple,AbstractDict} && all(k -> k isa Symbol, keys(bindings)) ||
        throw(ArgumentError("supply a named tuple or symbol-keyed dictionary of bindings"))
    supplied = Dict{Symbol,Any}()
    for name in spec.required
        haskey(bindings, name) || throw(ArgumentError("missing procedure binding: $name"))
        value = bindings[name]
        value isa Module && throw(ArgumentError("procedure bindings cannot be modules"))
        supplied[name] = value
    end
    isempty(spec.parameters) && return stored_body(
        StoredProcedureValues(supplied, Set{Symbol}(), Set{Symbol}(), nothing, Ref(PROCEDURE_TREE_LIMIT),
                              spec.exports, nothing), spec.tree)
    function build(algebras...)
        scope = copy(supplied)
        for (name, algebra) in zip(spec.parameters, algebras)
            scope[name] = algebra
        end
        local_scope = StoredProcedureValues(scope, Set{Symbol}(spec.parameters), Set{Symbol}(), nothing,
                                           Ref(PROCEDURE_TREE_LIMIT), spec.exports, nothing)
        return stored_body(local_scope, spec.tree)
    end
    return AlgebraProcedure(spec.parameters, build, spec.tree)
end
