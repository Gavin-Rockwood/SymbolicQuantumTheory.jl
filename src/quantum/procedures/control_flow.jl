procedure_entries(body) = filter(entry -> !(entry isa LineNumberNode), body.args)
procedure_scope_entries(body) = Meta.isexpr(body, :block) ? procedure_entries(body) : (body,)

function procedure_inline_step(entry)
    arrow = entry.args[3]
    Meta.isexpr(arrow, :->) || return nothing
    length(entry.args) == 3 && length(arrow.args) == 2 && procedure_identifier(first(arrow.args)) ||
        throw(ArgumentError("an inline @step requires one named argument and no separate step arguments"))
    name, body = arrow.args
    expressions = procedure_scope_entries(body)
    length(expressions) == 1 || throw(ArgumentError("an inline @step requires one body expression"))
    return name, only(expressions)
end

function procedure_assignment_names(lhs)
    names = Meta.isexpr(lhs, :tuple) ? lhs.args : (lhs,)
    all(name -> name isa Symbol && Base.isidentifier(name), names) ||
        throw(ArgumentError("assign to local names or a tuple of names"))
    return filter(procedure_identifier, collect(Symbol, names))
end

function procedure_statement(entry)
    if Meta.isexpr(entry, :(=), 2)
        lhs = first(entry.args)
        if Meta.isexpr(lhs, :ref, 2) && procedure_identifier(first(lhs.args))
            return :set
        end
        procedure_assignment_names(lhs)
        return :assign
    elseif Meta.isexpr(entry, :macrocall) && length(entry.args) >= 3 &&
           first(entry.args) === Symbol("@step")
        return :step
    elseif Meta.isexpr(entry, :for, 2)
        header, body = entry.args
        Meta.isexpr(header, :(=), 2) && procedure_identifier(first(header.args)) && Meta.isexpr(body, :block) ||
            throw(ArgumentError("expected a single loop variable in for name in iterator"))
        return :loop
    elseif entry isa Expr && entry.head in (:if, :elseif)
        length(entry.args) in (2, 3) && Meta.isexpr(entry.args[2], :block) ||
            throw(ArgumentError("expected a condition and a statement block in $(entry.head)"))
        if length(entry.args) == 3
            alternative = entry.args[3]
            (Meta.isexpr(alternative, :block) || Meta.isexpr(alternative, :elseif)) ||
                throw(ArgumentError("expected an else block or elseif clause"))
        end
        procedure_condition(entry)
        return :branch
    end
    throw(ArgumentError("expected a local assignment, local dictionary write, @step, for, or if; got $(repr(entry))"))
end

function procedure_condition(entry)
    condition = first(entry.args)
    entry.head === :elseif || return condition
    Meta.isexpr(condition, :block) ||
        throw(ArgumentError("expected a condition block in elseif"))
    tests = procedure_entries(condition)
    length(tests) == 1 ||
        throw(ArgumentError("expected exactly one condition in elseif"))
    return only(tests)
end

function validate_procedure_read(value, unavailable)
    isempty(unavailable) && return nothing
    if value isa Symbol
        value in unavailable &&
            throw(ArgumentError("procedure local $value is unavailable here"))
    elseif value isa Expr && value.head !== :quote
        if value.head in (:(=), :kw) && length(value.args) == 2
            validate_procedure_read(last(value.args), unavailable)
        elseif value.head === :let && length(value.args) == 2
            locals = copy(unavailable)
            for binding in procedure_scope_entries(first(value.args))
                validate_procedure_read(binding isa Symbol ? nothing : binding, locals)
                lhs = binding isa Symbol ? binding : first(binding.args)
                for name in procedure_assignment_names(lhs)
                    delete!(locals, name)
                end
            end
            validate_procedure_read(last(value.args), locals)
        elseif value.head === :-> && length(value.args) == 2
            locals = copy(unavailable)
            lhs, body = value.args
            if lhs isa Symbol || Meta.isexpr(lhs, :tuple) && all(arg -> arg isa Symbol, lhs.args)
                for name in procedure_assignment_names(lhs)
                    delete!(locals, name)
                end
            end
            validate_procedure_read(body, locals)
        else
            foreach(arg -> validate_procedure_read(arg, unavailable), value.args)
        end
    end
    return nothing
end

function validate_procedure_scope(body, locals, unavailable, exports, step_count)
    writes = Symbol[]
    location = nothing
    for (index, entry) in pairs(Meta.isexpr(body, :block) ? body.args : (body,))
        if entry isa LineNumberNode
            location = entry
            continue
        end
        try
            action = procedure_statement(entry)
            if action === :assign
                lhs, rhs = entry.args
                validate_procedure_read(rhs, unavailable)
                owned = lhs isa Symbol && !haskey(locals, :Dict) && Meta.isexpr(rhs, :call) && !isempty(rhs.args) &&
                        first(rhs.args) === :Dict
                for name in procedure_assignment_names(lhs)
                    locals[name] = owned
                    delete!(unavailable, name)
                    push!(writes, name)
                end
            elseif action === :set
                lhs, rhs = entry.args
                name, key = lhs.args
                get(locals, name, false) ||
                    throw(ArgumentError("writes through $name require a local dictionary built with Dict(...)"))
                validate_procedure_read(key, unavailable)
                validate_procedure_read(rhs, unavailable)
            elseif action === :step
                foreach(arg -> validate_procedure_read(arg, unavailable), entry.args[3:end])
                step_count[] += 1
            elseif action === :loop
                header, loop_body = entry.args
                name, iterator = header.args
                validate_procedure_read(iterator, unavailable)
                inner_unavailable = copy(unavailable)
                delete!(inner_unavailable, name)
                changed = true
                names = Symbol[]
                while changed
                    changed = false
                    inner = copy(locals)
                    inner[name] = false
                    escaped = copy(inner_unavailable)
                    assigned = validate_procedure_scope(loop_body, inner, escaped, exports, step_count)
                    names = filter(n -> n !== name && haskey(locals, n), assigned)
                    for n in names
                        if locals[n] && !inner[n]
                            locals[n] = false
                            changed = true
                        end
                    end
                    union!(unavailable, filter(n -> !haskey(locals, n), keys(inner)), escaped)
                end
                haskey(locals, name) || push!(unavailable, name)
                exports[entry] = names
                append!(writes, names)
            else
                validate_procedure_read(procedure_condition(entry), unavailable)
                yes, no = copy(locals), copy(locals)
                yes_unavailable, no_unavailable = copy(unavailable), copy(unavailable)
                yes_writes = validate_procedure_scope(entry.args[2], yes, yes_unavailable, exports, step_count)
                no_writes = length(entry.args) == 3 ?
                    validate_procedure_scope(entry.args[3], no, no_unavailable, exports, step_count) : Symbol[]
                names = Symbol[]
                union!(unavailable, yes_unavailable, no_unavailable)
                for name in union(yes_writes, no_writes)
                    if haskey(yes, name) && haskey(no, name)
                        locals[name] = yes[name] && no[name]
                        delete!(unavailable, name)
                        push!(names, name)
                    else
                        push!(unavailable, name)
                    end
                end
                exports[entry] = names
                append!(writes, names)
            end
        catch error
            error isa ArgumentError || rethrow()
            site = location === nothing ? "statement $index" : "$(location.file):$(location.line)"
            throw(ArgumentError("$site: $(error.msg)"))
        end
    end
    return unique!(writes)
end

function validate_procedure_body(body, parameters=(); exports=IdDict{Expr,Vector{Symbol}}())
    locals = Dict{Symbol,Bool}(name => false for name in parameters)
    count = Ref(0)
    validate_procedure_scope(body, locals, Set{Symbol}(), exports, count)
    count[] > 0 || throw(ArgumentError("@procedure needs at least one @step"))
    return nothing
end
