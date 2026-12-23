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
        throw(ArgumentError("expected $(length(names)) algebra arguments after the expression, got $(length(algebras))"))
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

function procedure_block(body, tree)
    # Each let binding sees the previous bindings, including when the caller
    # has a local with the same name. Step arguments are captured in order.
    algebras = gensym(:algebras)
    bindings = Expr(:block, :($algebras = (;)))
    steps = Expr(:tuple)
    for entry in body.args
        entry isa LineNumberNode && continue
        if Meta.isexpr(entry, :(=))
            lhs = first(entry.args)
            names = Meta.isexpr(lhs, :tuple) ? lhs.args : (lhs,)
            push!(bindings.args, entry)
            for name in names
                name isa Symbol || throw(ArgumentError("assign to local names inside @procedure"))
                all(==('_'), string(name)) && continue
                record = GlobalRef(@__MODULE__, :procedure_algebra)
                push!(bindings.args, :($algebras = $record($algebras, $(QuoteNode(name)), $name)))
            end
        else
            step = gensym(:step)
            push!(bindings.args, Expr(:(=), step, procedure_step_call(entry)))
            push!(steps.args, step)
        end
    end
    isempty(steps.args) && throw(ArgumentError("@procedure needs at least one @step"))
    call = Expr(:call, GlobalRef(@__MODULE__, :QuantumProcedure), steps, algebras, QuoteNode(tree))
    return Expr(:let, bindings, Expr(:block, call))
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
first argument. Without algebra inputs, assignments and step arguments are
evaluated once when the procedure is built. With algebra inputs, they are
evaluated once per call, using the supplied `QAlgebra` instances. Call
`procedure(H, left, right)` to bind `q1` and `q2`. Use `(q1,)` for one
anonymous input. The named form also binds the returned callable.
Assignments between steps stay local. Algebra instances such as
`b = Boson(:b)` are available after a call as `history.algebras.b`.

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
    call = procedure_block(last(args), tree)
    if !isempty(parameters)
        factory = Expr(:->, Expr(:tuple, parameters...), call)
        call = Expr(:call, GlobalRef(@__MODULE__, :AlgebraProcedure),
                    QuoteNode(parameters), factory, QuoteNode(tree))
    end
    return esc(name === nothing ? call : Expr(:(=), name, call))
end

include("loader.jl")
include("storage.jl")
