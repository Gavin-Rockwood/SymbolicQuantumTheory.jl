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
const PROCEDURE_BUILTINS = merge(PROCEDURE_LEGACY_BUILTINS, Dict{Symbol,Any}(
    :propagator => propagator, :dyson => dyson, :magnus => magnus, :fer => fer,
    :commutator_free => commutator_free,
    :factor_integrals => factor_integrals, :evaluate_integrals => evaluate_integrals,
))

# The first pass checks the entire grammar and resolves names. Only the
# second pass has a value environment and can invoke trusted functions.
struct ProcedureInputs
    locals::Set{Symbol}
    required::Vector{Symbol}
    builtins::Dict{Symbol,Any}
end

const PROCEDURE_TREE_LIMIT = 16384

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
    if name in scope.locals
        operation && throw(ArgumentError("a stored call must name a registered operation"))
    elseif !haskey(scope.builtins, name) && !(name in scope.required)
        push!(scope.required, name)
    end
    return nothing
end

function stored_name(scope::Dict, name; operation=false)
    return haskey(scope, name) ? scope[name] : PROCEDURE_BUILTINS[name]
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
    for (name, part) in zip(names, values)
        scope[name] = part
        algebras = procedure_algebra(algebras, name, part)
    end
    return algebras
end

function stored_body(scope, tree)
    steps = ProcedureStep[]
    algebras = (;)
    has_step = false
    for entry in last(tree.args).args
        if Meta.isexpr(entry, :(=), 2)
            algebras = stored_assignment!(scope, algebras, entry.args...)
        elseif Meta.isexpr(entry, :macrocall) && length(entry.args) >= 3 &&
               first(entry.args) === Symbol("@step")
            step = stored_call(scope, entry.args[3], entry.args[4:end]; step=true)
            has_step = true
            scope isa ProcedureInputs || push!(steps, step)
        else
            throw(ArgumentError("a stored procedure requires assignments and @step declarations"))
        end
    end
    has_step || throw(ArgumentError("a procedure requires at least one step"))
    scope isa ProcedureInputs && return scope.required
    return QuantumProcedure(Tuple(steps), algebras, tree)
end

function checked_procedure(tree; builtins=PROCEDURE_BUILTINS)
    check_procedure_data(tree)
    tree = procedure_syntax(tree)
    tree.head === :macrocall && length(tree.args) in (3, 4) &&
        first(tree.args) === Symbol("@procedure") && Meta.isexpr(last(tree.args), :block) ||
        throw(ArgumentError("expected an @procedure declaration"))
    parameters = length(tree.args) == 3 ? () : last(procedure_signature(tree.args[3]))
    scope = ProcedureInputs(Set{Symbol}(parameters), Symbol[], builtins)
    required = stored_body(scope, tree)
    return (; tree, parameters, required)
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

As in `examples/transmon_procedure.yaml`, use local assignments, `@step`,
direct named calls, arithmetic, adjoints, public algebra members, tuples,
vectors, dictionaries, indexing, explicit keywords and argument splats.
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
    isempty(spec.parameters) && return stored_body(supplied, spec.tree)
    function build(algebras...)
        scope = copy(supplied)
        for (name, algebra) in zip(spec.parameters, algebras)
            scope[name] = algebra
        end
        return stored_body(scope, spec.tree)
    end
    return AlgebraProcedure(spec.parameters, build, spec.tree)
end
