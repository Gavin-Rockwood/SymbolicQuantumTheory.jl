const ProcedureDefinition = Pair{Symbolics.Num,Number}

"""
Ordered `steps` of one procedure run and its reversible scalar `definitions`.
Index by a shorthand variable, as in `history[ω]`, to obtain its defining
coefficient. `substitute(H, history)` restores these coefficients in reverse
stage order. Operator replacements and truncations remain in the step log.
"""
mutable struct ProcedureHistory
    const steps::Vector{ProcedureStep}
    const definitions::Vector{ProcedureDefinition}
    const stages::Vector{UnitRange{Int}}
    algebras::NamedTuple
end

ProcedureHistory(algebras::NamedTuple=(;)) =
    ProcedureHistory(ProcedureStep[], ProcedureDefinition[], UnitRange{Int}[], algebras)

Base.length(history::ProcedureHistory) = length(history.definitions)
Base.iterate(history::ProcedureHistory, state...) = iterate(history.definitions, state...)
Base.eltype(::Type{ProcedureHistory}) = ProcedureDefinition
Base.keys(history::ProcedureHistory) = first.(history.definitions)
Base.haskey(history::ProcedureHistory, name) = any(p -> isequal(first(p), name), history)

function Base.getindex(history::ProcedureHistory, name)
    for (key, value) in history
        isequal(key, name) && return value
    end
    throw(KeyError(name))
end

function Base.show(io::IO, history::ProcedureHistory)
    count = length(history.steps)
    print(io, "ProcedureHistory(", count, count == 1 ? " step" : " steps")
    if !isempty(history)
        print(io, ", ")
        join(io, keys(history), ", ")
    end
    print(io, ')')
end

function substitute(expr::QExpr, history::ProcedureHistory)
    for stage in Iterators.reverse(history.stages)
        expr = substitute(expr, Dict(view(history.definitions, stage)))
    end
    return expr
end

function parameter_history(definitions, templates, relations; max_terms=4096)
    step = procedure_step(parameterize, templates...; relations, max_terms)
    entries = ProcedureDefinition[definitions...]
    return ProcedureHistory([step], entries, [1:length(entries)], (;))
end

function append_definitions!(history, definitions)
    isempty(definitions) && return
    # A name introduced later must not capture an earlier physical input.
    # Each incoming stage has already checked freshness within that stage.
    reserved = Set{Symbolics.Num}()
    for (name, value) in history
        push!(reserved, name)
        union!(reserved, procedure_variables(value))
    end
    for (name, _) in definitions
        name in reserved && throw(ArgumentError("$name already occurs in a previous definition"))
    end
    start = length(history) + 1
    append!(history.definitions, definitions)
    push!(history.stages, start:length(history))
end

function append_history!(history, stage)
    for (name, value) in pairs(stage.algebras)
        history.algebras = procedure_algebra(history.algebras, name, value)
    end
    append!(history.steps, stage.steps)
    for indices in stage.stages
        append_definitions!(history, view(stage.definitions, indices))
    end
end

procedure_variables(value::Number) = Set{Symbolics.Num}()
procedure_variables(value::Symbolics.Num) = Set(Symbolics.Num.(Symbolics.get_variables(value)))
procedure_variables(value::Complex) =
    union(procedure_variables(real(value)), procedure_variables(imag(value)))

# Record a shorthand only when a fresh scalar name actually appeared. A
# flattened scalar sum may have lost the requested subexpression, and two
# different simultaneous replacements may introduce the same name.
function record_substitutions!(history, before, after, replacements)
    before === after && return
    replacements isa Union{Pair,AbstractDict} || return
    rules = replacements isa Pair ? (replacements,) : replacements
    candidates = [to => from for (from, to) in rules if
                  from isa Symbolics.Num && to isa Symbolics.Num &&
                  SymbolicUtils.issym(Symbolics.value(to)) && !isempty(Symbolics.get_variables(from))]
    isempty(candidates) && return
    for (name, _) in candidates
        haskey(history, name) &&
            throw(ArgumentError("procedure already defines $name"))
    end
    introduced = setdiff(procedure_variables(after), procedure_variables(before))
    filter!(pair -> first(pair) in introduced, candidates)
    for (name, _) in candidates
        count(pair -> name in procedure_variables(last(pair)), rules) == 1 ||
            throw(ArgumentError("ambiguous substitutions introducing $name"))
    end
    append_definitions!(history, candidates)
end
