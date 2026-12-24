struct CompilationInputs{P<:Tuple,K<:Tuple}
    parameters::P
    keys::K
    fixed::Dict{Symbolics.Num,Number}
    auto_time_dependence::Bool
end

compilation_real_value(value) = value isa Real && is_concrete_scalar(value) && isfinite(value)

function compilation_input_names(variables)
    names = Dict{String,Union{Symbolics.Num,Nothing}}()
    for variable in variables
        name = string(compilation_parameter_name(variable))
        names[name] = haskey(names, name) ? nothing : variable
    end
    return names
end

function compilation_input_identity(selector, variables, names)
    if selector isa Union{AbstractString,Symbol}
        name = string(selector)
        if haskey(names, name)
            variable = names[name]
            variable === nothing &&
                throw(ArgumentError("ambiguous parameter name $(repr(name)), select a Symbolics identity"))
            return variable
        end
    elseif compilation_parameter(selector)
        selector in variables && return selector
    else
        throw(ArgumentError("parameter selectors must be atomic real Symbolics variables or full names"))
    end
    throw(ArgumentError("unknown compilation parameter $(repr(selector))"))
end

function compilation_references(parameters, variables, names)
    fixed = Dict{Symbolics.Num,Number}()
    selectors = Dict{Symbolics.Num,Any}()
    parameters === nothing && return fixed, selectors
    for (key, value) in parameters
        variable = compilation_input_identity(key, variables, names)
        haskey(selectors, variable) &&
            throw(ArgumentError("duplicate reference selectors for $(repr(variable))"))
        selectors[variable] = key
        ismissing(value) && continue
        compilation_real_value(value) ||
            throw(ArgumentError("parameter references must be finite concrete real numbers or missing"))
        fixed[variable] = isbits(value) ? value : deepcopy(value)
    end
    return fixed, selectors
end

function compilation_inputs(expr, parameters, free_parameters, auto_time_dependence)
    auto_time_dependence isa Bool || throw(ArgumentError("auto_time_dependence must be a Bool"))
    if parameters isa Union{Tuple,AbstractVector}
        free_parameters === nothing ||
            throw(ArgumentError("use a reference dictionary with explicit free_parameters"))
        free_parameters, parameters = parameters, nothing
    elseif parameters !== nothing && !(parameters isa AbstractDict)
        throw(ArgumentError("parameters must be a reference dictionary or an ordered list of free inputs"))
    end
    if free_parameters !== nothing && !(free_parameters isa Union{Tuple,AbstractVector})
        throw(ArgumentError("free_parameters must be a tuple or vector of parameter selectors"))
    end

    variables = compilation_variables!(Set{Symbolics.Num}(), expr)
    all(compilation_parameter, variables) ||
        throw(ArgumentError("compilation parameters must be atomic real Symbolics variables"))
    names = compilation_input_names(variables)
    fixed, reference_keys = compilation_references(parameters, variables, names)
    if free_parameters === nothing
        inferred = [variable for variable in variables if !haskey(fixed, variable)]
        allunique(map(compilation_parameter_name, inferred)) ||
            throw(ArgumentError("select free parameters with matching names by their Symbolics identities"))
        free = Tuple(sort!(inferred; by=compilation_parameter_name))
        selectors = map(variable -> get(reference_keys, variable, variable), free)
    else
        selectors = Tuple(free_parameters)
        free = map(selector -> compilation_input_identity(selector, variables, names), selectors)
        allunique(free) || throw(ArgumentError("free parameter selectors must be distinct"))
        for variable in setdiff(variables, free)
            haskey(fixed, variable) ||
                throw(ArgumentError("missing reference value for $(repr(variable))"))
        end
        foreach(variable -> delete!(fixed, variable), free)
    end
    return CompilationInputs(free, selectors, fixed, auto_time_dependence)
end

function check_runtime_keys(inputs, values)
    length(values) == length(inputs.keys) && all(key -> haskey(values, key), inputs.keys) ||
        throw(ArgumentError("parameter keys must match the plan's runtime inputs"))
    return nothing
end

function checked_runtime_value(value, key)
    compilation_real_value(value) ||
        throw(ArgumentError("runtime parameter $(repr(key)) must be a finite concrete real number"))
    return value
end

function runtime_variables(inputs::CompilationInputs, values::AbstractDict)
    check_runtime_keys(inputs, values)
    return map(key -> checked_runtime_value(values[key], key), inputs.keys)
end

function check_runtime_time(time)
    compilation_real_value(time) || throw(ArgumentError("the runtime time must be a finite concrete real number"))
    return nothing
end

function timed_runtime_value(key, values, time, auto_time_dependence)
    value = values[key]
    if auto_time_dependence && !(value isa Number)
        applicable(value, time) ||
            throw(ArgumentError("runtime parameter $(repr(key)) must be a real number or a callable of time"))
        value = value(time)
    end
    return checked_runtime_value(value, key)
end

function runtime_variables(inputs::CompilationInputs, values::AbstractDict, time::Real)
    check_runtime_keys(inputs, values)
    check_runtime_time(time)
    return map(key -> timed_runtime_value(key, values, time, inputs.auto_time_dependence), inputs.keys)
end

function runtime_variables(inputs::CompilationInputs, values::AbstractDict, time::Real, positions::Tuple)
    check_runtime_time(time)
    all(position -> haskey(values, inputs.keys[position]), positions) ||
        throw(ArgumentError("parameter keys must include the term's runtime inputs"))
    return ntuple(length(inputs.keys)) do position
        position in positions || return nothing
        return timed_runtime_value(inputs.keys[position], values, time, inputs.auto_time_dependence)
    end
end
