function numeric_assignments(assignments)
    operators = Dict{CanonicalExpr,Any}()
    kets = Dict{CanonicalExpr,Any}()
    for (key, value) in assignments
        key isa CanonicalExpr || throw(ArgumentError("numerical assignment keys must be canonical operators or kets"))
        role = quantum_role(key)
        if role === :operator
            compilation_word_kind(key) !== nothing && length(canonical_expression_systems(key)) == 1 ||
                throw(ArgumentError("operator assignments require single-space atoms, adjoints or scalar-free products"))
            matrix, _ = compilation_binding_data(value)
            size(matrix, 1) == size(matrix, 2) || throw(DimensionMismatch("operator assignments require square matrices"))
            operators[key] = value
        elseif role === :ket
            numeric_ket_binding_data(value)
            kets[key] = value
        else
            throw(ArgumentError("numerical assignment keys must be canonical operators or kets"))
        end
    end
    return operators, kets
end

function numeric_spaces(expr, kets, spaces, relations)
    if spaces !== nothing
        ordered = spaces isa Union{Tuple,AbstractVector} ? Tuple(spaces) : (spaces,)
        return map(space -> compilation_space(space, relations), ordered)
    end
    support = Set(boundary.space for boundary in quantum_endpoint_data(expr).outputs)
    inferred = Tuple(system for system in canonical_expression_systems(expr) if system in support)
    length(inferred) <= 1 && return inferred
    order = nothing
    for key in keys(kets)
        systems = canonical_expression_systems(key)
        length(systems) == length(inferred) && Set(systems) == support || continue
        order === nothing || isequal(order, systems) ||
            throw(ArgumentError("joint ket assignments suggest different tensor orders; specify spaces explicitly"))
        order = systems
    end
    return something(order, inferred)
end

function numeric_references(values, variables)
    names = compilation_input_names(variables)
    active = filter(values) do (selector, _)
        if selector isa Union{AbstractString,Symbol}
            return haskey(names, string(selector))
        end
        compilation_parameter(selector) ||
            throw(ArgumentError("value assignment keys must be atomic real Symbolics variables or names"))
        return selector in variables
    end
    fixed, _ = compilation_references(active, variables, names)
    return fixed
end

numeric_operator_evolution(plan, time) =
    throw(ArgumentError("load QuantumToolbox to convert an operator with unresolved numerical parameters"))

"""
    NumericalEvaluator

A reusable numerical conversion created by `to_numeric(...; return_evaluator=true)`.
Call it with no arguments to use the original scalar values, or with a
dictionary overriding selected parameters by Symbolics variable or full name.
Unrelated variables and names are ignored. An override applies only to that
call. Use `missing` to clear a default
when the backend supports an unresolved value.

The evaluator snapshots explicit numerical bindings and keeps its basis
layout fixed. Resolve symbolic basis labels before preparing a ket. Ket
generators run during preparation for potentially active local basis
members, and their numerical results are reused on later calls.
Scalar operations that cannot be lowered to the reusable evaluator may
still be supported by one-shot conversion.
"""
struct NumericalEvaluator{B,P<:Tuple,V<:Tuple}
    backend::B
    parameters::P
    defaults::V
    identities::Dict{Symbolics.Num,Int}
    names::Dict{String,Int}
end

function NumericalEvaluator(backend, parameters::Tuple, fixed::AbstractDict)
    identities = Dict{Symbolics.Num,Int}(parameter => index for (index, parameter) in pairs(parameters))
    names = Dict{String,Int}()
    for (parameter, index) in identities
        name = string(compilation_parameter_name(parameter))
        names[name] = haskey(names, name) ? 0 : index
    end
    defaults = map(parameter -> get(fixed, parameter, missing), parameters)
    return NumericalEvaluator(backend, parameters, defaults, identities, names)
end

(evaluator::NumericalEvaluator)() = evaluator.backend(evaluator.defaults)

function (evaluator::NumericalEvaluator)(overrides::AbstractDict)
    isempty(overrides) && return evaluator()
    values = collect(Union{Missing,Number}, evaluator.defaults)
    updated = falses(length(values))
    for (selector, value) in overrides
        slot = if selector isa Union{Symbol,AbstractString}
            name = string(selector)
            index = get(evaluator.names, name, -1)
            index == 0 &&
                throw(ArgumentError("ambiguous parameter name $(repr(name)), select a Symbolics identity"))
            index
        elseif compilation_parameter(selector)
            get(evaluator.identities, selector, -1)
        else
            throw(ArgumentError("parameter selectors must be atomic real Symbolics variables or full names"))
        end
        slot > 0 || continue
        updated[slot] && throw(ArgumentError("duplicate overrides for $(repr(evaluator.parameters[slot]))"))
        ismissing(value) || compilation_real_value(value) ||
            throw(ArgumentError("parameter overrides must be finite concrete real numbers or missing"))
        values[slot] = isbits(value) ? value : deepcopy(value)
        updated[slot] = true
    end
    return evaluator.backend(Tuple(values))
end

function numeric_evaluator_result(backend, parameters, fixed)
    evaluator = NumericalEvaluator(backend, parameters, fixed)
    return evaluator(), evaluator
end

"""
    to_numeric(expr, assignments=Dict(), value_assignment=Dict();
               time=nothing, spaces=nothing, states=nothing, labels=nothing,
               scalar=1, energy_shift=0, herm_check=0, max_terms=4096,
               storage=:auto, max_dims=1000, integrator=nothing, return_evaluator=false)

Convert a canonical operator or ket using a dictionary mapping symbolic
operators to numerical matrices or kets to numerical vectors. The dictionary
may contain both kinds of assignment. Native QuantumToolbox assignments retain
the corresponding operator or ket type. Use `scalar` to scale the complete
numerical result.

Symbolic coefficients use the common floating precision of the bound data,
fixed values and explicit scaling. With exact inputs, algebraic results can
remain exact. QuantumToolbox evolution evaluates live scalar coefficients in
the native operator's fixed storage precision.

For kets, use `states` to supply a callable that converts basis labels
to vectors or native ket objects, or a dictionary from bound basis
families to such callables. Explicit ket assignments take precedence.

For direct ket coordinates, supply an orthonormal bound family or ordered
tuple of families as `states`, and finite `labels` as in [`operator_matrix`](@ref).
For example, `states=(q.number, r.number), labels=(0:4, 0:4)` uses the first
family as the slowest varying factor. Only amplitudes inside the selected
basis are evaluated. Optional `spaces` must match the family order. Ket
assignments override these coordinates. A non-Cartesian joint selection
accepts only raw vectors assigned to whole joint kets, in the selected order.

`value_assignment` fixes scalar coefficients by Symbolics variable or
unambiguous full name. With QuantumToolbox loaded, remaining operator
variables produce a `QobjEvo` whose parameters are indexed by their Symbolics
variables. Set `time` to the variable receiving solver time. A fixed operator
or ket returns its numerical value directly. Use `return_evaluator=true`
to also return a callable that reuses the prepared conversion with scalar
overrides.

The first system varies slowest. Specify `spaces` to choose the tensor order.
By default a full-support joint ket assignment establishes the order if
available, otherwise systems follow their first occurrence in `expr`.
"""
function to_numeric(expr::CanonicalExpr, assignments::AbstractDict=Dict(),
                    value_assignment::AbstractDict=Dict(); time=nothing, spaces=nothing,
                    states=nothing, labels=nothing,
                    scalar=1, energy_shift=0, herm_check=0, max_terms=4096,
                    storage=:auto, max_dims=1000, integrator=nothing, return_evaluator::Bool=false)
    relations = Relations()
    role = quantum_role(expr, relations)
    role in (:operator, :ket) || throw(ArgumentError("to_numeric requires a canonical operator or ket"))
    states === nothing || role === :ket || throw(ArgumentError("states generators require a ket expression"))
    labels === nothing || role === :ket || throw(ArgumentError("labels require a ket expression"))
    time === nothing || compilation_parameter(time) ||
        throw(ArgumentError("time must be an atomic real Symbolics variable"))
    operators, kets = numeric_assignments(assignments)
    systems = labels !== nothing && spaces === nothing ? () : numeric_spaces(expr, kets, spaces, relations)
    allunique(systems) || throw(ArgumentError("the numerical layout cannot repeat a Hilbert space"))
    if role === :ket
        time === nothing && iszero(energy_shift) && iszero(herm_check) && integrator === nothing ||
            throw(ArgumentError("time, energy shifts, Hermiticity cleanup and integrators require an operator expression"))
        checked_compilation_scalar(scalar)
        variables = collect_free_indices!(Set{Symbolics.Num}(), expr, true)
        fixed = numeric_references(value_assignment, variables)
        parameters = return_evaluator ?
                     Tuple(sort!(collect(variables); by=compilation_parameter_name)) : nothing
        if labels !== nothing
            layout = spaces === nothing ? nothing : systems
            if !return_evaluator
                return enumerated_numeric_ket(expr, states, labels, layout, kets, operators, fixed;
                                              max_terms, max_dims, storage, scalar)
            end
            backend = enumerated_numeric_ket(expr, states, labels, layout, kets, operators, fixed;
                                             max_terms, max_dims, storage, scalar, prepare_parameters=parameters)
            return numeric_evaluator_result(backend, parameters, fixed)
        end
        filter!(pair -> all(system -> system in systems, canonical_expression_systems(first(pair))), kets)
        filter!(pair -> only(canonical_expression_systems(first(pair))) in systems, operators)
        if !return_evaluator
            return numeric_ket(expr, systems, kets, operators, fixed; max_terms, max_dims, storage, states, scalar)
        end
        backend = numeric_ket(expr, systems, kets, operators, fixed; max_terms, max_dims, storage,
                              states, scalar, prepare_parameters=parameters)
        return numeric_evaluator_result(backend, parameters, fixed)
    end

    filter!(pair -> only(canonical_expression_systems(first(pair))) in systems, operators)
    variables = contains_held_binding(expr) ? collect_free_indices!(Set{Symbolics.Num}(), expr, true) :
                compilation_variables!(Set{Symbolics.Num}(), expr)
    fixed = numeric_references(value_assignment, variables)
    time === nothing || !haskey(fixed, time) ||
        throw(ArgumentError("the solver time cannot also have a fixed numerical value"))
    if return_evaluator
        parameters = Tuple(sort!(collect(variables); by=compilation_parameter_name))
        backend = prepare_numeric_operator(expr, systems, operators; parameters, time, scalar, energy_shift,
                                           herm_check, max_terms, storage, max_dims, integrator)
        return numeric_evaluator_result(backend, backend.parameters, fixed)
    end
    plan = compile(expr, systems, operators; parameters=fixed, scalar, energy_shift, herm_check,
                   max_terms, storage, max_dims, integrator, preserve_precision=true)
    isempty(plan.parameters) && return plan()
    return numeric_operator_evolution(plan, any(isequal(time), plan.parameters) ? time : nothing)
end
