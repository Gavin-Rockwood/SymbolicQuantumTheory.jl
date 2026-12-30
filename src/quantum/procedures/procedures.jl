struct ProcedureStep
    operation
    args::Tuple
    kwargs::NamedTuple
end

procedure_step(operation, args...; kwargs...) = ProcedureStep(operation, args, (; kwargs...))

snapshot_step_arg(value) = value
snapshot_step_arg(value::AbstractDict) = copy(value)
snapshot_step(step) = ProcedureStep(step.operation, map(snapshot_step_arg, step.args),
                                    map(snapshot_step_arg, step.kwargs))

struct QuantumProcedure
    steps::Tuple{Vararg{ProcedureStep}}
    algebras::NamedTuple
    tree::Expr
end

# Supplying algebra arguments delays construction of the ordinary procedure
# until the step arguments can be bound to the caller's instances.
struct AlgebraProcedure{F}
    parameters::Tuple{Vararg{Symbol}}
    build::F
    tree::Expr
end

const StoredProcedure = Union{QuantumProcedure,AlgebraProcedure}

function (procedure::AlgebraProcedure)(input::QExpr, algebras...)
    names = procedure.parameters
    length(algebras) == length(names) ||
        throw(ArgumentError("call procedure(H, $(join(names, ", "))); expected $(length(names)) algebra arguments after H, got $(length(algebras))"))
    for (name, algebra) in zip(names, algebras)
        algebra isa QAlgebra || throw(ArgumentError("expected a QAlgebra instance for $name"))
    end
    return procedure.build(algebras...)(input)
end

function Base.show(io::IO, procedure::AlgebraProcedure)
    print(io, "QuantumProcedure(H, ")
    join(io, procedure.parameters, ", ")
    print(io, ')')
end

function procedure_algebra(algebras, name, value)
    value isa QAlgebra || return algebras
    if haskey(algebras, name)
        same_quantum_binding(algebras[name], value) ||
            throw(ArgumentError("conflicting procedure algebras for $name; use distinct local names"))
        return algebras
    end
    return merge(algebras, (; name => value))
end

include("history.jl")

procedure_step_name(step) =
    nameof(step.operation isa Function ? step.operation : typeof(step.operation))

Base.show(io::IO, step::ProcedureStep) = print(io, "@step ", procedure_step_name(step))

function Base.show(io::IO, procedure::QuantumProcedure)
    print(io, "QuantumProcedure(")
    join(io, map(procedure_step_name, procedure.steps), " → ")
    print(io, ')')
end

function (procedure::QuantumProcedure)(input::QExpr)
    history = ProcedureHistory(procedure.algebras)
    current = input
    for step in procedure.steps
        result = step.operation(current, step.args...; step.kwargs...)
        if result isa Tuple{QExpr,ProcedureHistory}
            current, stage = result
            append_history!(history, stage)
        elseif result isa QExpr
            push!(history.steps, snapshot_step(step))
            if step.operation === substitute && length(step.args) == 1
                record_substitutions!(history, current, result, only(step.args))
            end
            current = result
        else
            throw(ArgumentError("$step must return a QExpr or (QExpr, ProcedureHistory)"))
        end
    end
    return current, history
end

function procedure_step_call(entry)
    Meta.isexpr(entry, :macrocall) && entry.args[1] === Symbol("@step") &&
        length(entry.args) >= 3 ||
        throw(ArgumentError("expected a local assignment or @step function [arguments...] [keyword=value ...]"))
    call = Expr(:call, GlobalRef(@__MODULE__, :procedure_step), entry.args[3])
    for arg in entry.args[4:end]
        push!(call.args, Meta.isexpr(arg, :(=)) ? Expr(:kw, arg.args...) : arg)
    end
    return call
end

emit_procedure_step!(steps, step) = push!(steps, snapshot_step(step))

function finish_procedure(steps, algebras, tree)
    if isempty(steps)
        name = length(tree.args) == 4 ? first(procedure_signature(tree.args[3])) : nothing
        label = name === nothing ? "@procedure" : "@procedure $name"
        throw(ArgumentError("$label emitted no @step statements"))
    end
    return QuantumProcedure(Tuple(steps), algebras, tree)
end

include("control_flow.jl")

function procedure_lower_scope(body, result, steps, algebras, exports, record_names=nothing)
    bindings = Expr(:block)
    emit = GlobalRef(@__MODULE__, :emit_procedure_step!)
    record = GlobalRef(@__MODULE__, :procedure_algebra)
    for entry in procedure_scope_entries(body)
        action = procedure_statement(entry)
        if action === :assign
            push!(bindings.args, entry)
            for name in procedure_assignment_names(first(entry.args))
                (record_names === nothing || name in record_names) || continue
                capture = :($algebras[] = $record($algebras[], $(QuoteNode(name)), $name))
                push!(bindings.args, Expr(:(=), gensym(:capture), capture))
            end
        elseif action === :set || action === :step
            value = action === :set ? entry : :($emit($steps, $(procedure_step_call(entry))))
            push!(bindings.args, Expr(:(=), gensym(:statement), value))
        else
            names = exports[entry]
            record_here = record_names === nothing ? names : intersect(names, record_names)
            tuple = Expr(:tuple, names...)
            value = if action === :branch
                yes = procedure_lower_scope(entry.args[2], tuple, steps, algebras, exports, record_here)
                no = length(entry.args) == 3 ?
                    procedure_lower_scope(entry.args[3], tuple, steps, algebras, exports, record_here) : tuple
                Expr(:if, procedure_condition(entry), yes, no)
            else
                state = gensym(:loop_state)
                header, loop_body = entry.args
                iteration = procedure_lower_scope(loop_body, tuple, steps, algebras, exports, record_here)
                locals = isempty(names) ? Expr(:block) : Expr(:block, Expr(:(=), tuple, state))
                update = Expr(:let, locals, Expr(:block, Expr(:(=), state, iteration)))
                loop = Expr(:for, header, Expr(:block, update))
                Expr(:let, Expr(:(=), state, tuple), Expr(:block, loop, state))
            end
            lhs = isempty(names) ? gensym(:statement) : tuple
            push!(bindings.args, Expr(:(=), lhs, value))
        end
    end
    return Expr(:let, bindings, Expr(:block, result))
end

function procedure_block(body, tree, parameters=())
    # Sequential let bindings preserve the caller value in the RHS of
    # a same-name assignment. Control statements return the bindings
    # that remain visible at the next statement.
    exports = IdDict{Expr,Vector{Symbol}}()
    validate_procedure_body(body, parameters; exports)
    algebras, steps = gensym(:algebras), gensym(:steps)
    constructor = GlobalRef(@__MODULE__, :finish_procedure)
    result = :($constructor($steps, $algebras[], $(QuoteNode(tree))))
    statements = procedure_lower_scope(body, result, steps, algebras, exports)
    step_type = GlobalRef(@__MODULE__, :ProcedureStep)
    bindings = Expr(:block, :($algebras = $(GlobalRef(Core, :Ref)){$(GlobalRef(Core, :NamedTuple))}((;))),
                    :($steps = $step_type[]))
    return Expr(:let, bindings, Expr(:block, statements))
end

procedure_identifier(name) =
    name isa Symbol && Base.isidentifier(name) && !all(==('_'), string(name))

function procedure_signature(header)
    if procedure_identifier(header)
        return header, ()
    elseif Meta.isexpr(header, :tuple)
        name, parameters = nothing, Tuple(header.args)
    elseif Meta.isexpr(header, :call) && !isempty(header.args) && procedure_identifier(first(header.args))
        name, parameters = first(header.args), Tuple(header.args[2:end])
    else
        throw(ArgumentError("expected @procedure [name] [(algebras...)] begin ... end"))
    end
    all(procedure_identifier, parameters) && allunique(parameters) ||
        throw(ArgumentError("procedure algebra inputs must be distinct names"))
    return name, parameters
end

# Keep the declaration before lowering, without expanding macros or capturing
# caller locations. Julia reserves the second macrocall argument for the line.
function procedure_syntax(node)
    node isa Expr || return node
    if node.head === :macrocall && length(node.args) >= 2
        return Expr(:macrocall, first(node.args), nothing, map(procedure_syntax, node.args[3:end])...)
    elseif Meta.isexpr(node, :->, 2)
        argument, body = map(procedure_syntax, node.args)
        return Expr(:->, argument, Meta.isexpr(body, :block) ? body : Expr(:block, body))
    end
    return Expr(node.head, (procedure_syntax(a) for a in node.args if !(a isa LineNumberNode))...)
end

"""Return a copy of a procedure's Julia declaration, without source locations."""
procedure_tree(procedure::StoredProcedure) = deepcopy(procedure.tree)

"""
    procedure = @procedure begin
        @step operation args... keyword=value
    end
    @procedure name begin ... end
    procedure = @procedure (q1, q2) begin ... end
    @procedure name(q1, q2) begin ... end

Build a reusable calculation. `@step` passes the current expression as the
first argument. Use `@step H -> operation(H, argument(H))` to compute
arguments from the expression at execution time. Without algebra inputs,
assignments and ordinary step arguments are evaluated once when the procedure
is built. With algebra inputs, they are
evaluated once per call, using the supplied `QAlgebra` instances. Call
`procedure(H, left, right)` to bind `q1` and `q2`. Use `(q1,)` for one
anonymous input. The named form also binds the returned callable.
Assignments between steps stay local. Algebra instances such as
`b = Boson(:b)` are available after a call as `history.algebras.b`.

`for` and `if` build the sequence of steps before it runs. A loop can fill
a local `Dict()` for one substitution or emit a separate step per iteration.
Step arguments that are dictionaries are copied when the step is emitted.

```julia
@variables EC EJ ω
f = sqrt(8EC * EJ) - EC
procedure = @procedure begin
    @step substitute f => ω
    @step simplify
end
H_eff, history = procedure(f * b.N)
history[ω]                     # sqrt(8EC * EJ) - EC
substitute(H_eff, history)     # restore the physical coefficient

@procedure expand_cosine begin
    @step power_series at=cosine order=4
    @step expand
end
H4, history4 = expand_cosine(H)
```

Each call starts a new history. Custom steps may return a `QExpr` or a
`(QExpr, ProcedureHistory)` pair, so a procedure can itself be a step.
Use `history.steps` to inspect the operations. `parameterize` and scalar
`substitute` steps introducing fresh variables record definitions for
replay. Existing symbols and fixed numerical values only appear in the log.
"""
macro procedure(args...)
    length(args) in (1, 2) && Meta.isexpr(last(args), :block) ||
        throw(ArgumentError("expected @procedure [name] begin ... end"))
    name, parameters = length(args) == 1 ? (nothing, ()) : procedure_signature(first(args))
    tree = procedure_syntax(Expr(:macrocall, Symbol("@procedure"), nothing, args...))
    call = procedure_block(last(args), tree, parameters)
    if !isempty(parameters)
        factory = Expr(:->, Expr(:tuple, parameters...), call)
        call = Expr(:call, GlobalRef(@__MODULE__, :AlgebraProcedure),
                    QuoteNode(parameters), factory, QuoteNode(tree))
    end
    return esc(name === nothing ? call : Expr(:(=), name, call))
end

include("loader.jl")
include("storage.jl")
