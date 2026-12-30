import YAML
using OrderedCollections: OrderedDict

# Use insertion order for readability and for exact reconstruction of keyword
# arguments. Duplicate fields would silently change a calculation.
procedure_mapping(constructor, node) =
    YAML.construct_mapping(OrderedDict{Any,Any}, constructor, node; strict_unique_keys=true)

function procedure_document(io)
    constructors = Dict{Union{String,Nothing},Function}("tag:yaml.org,2002:map" => procedure_mapping)
    try
        return only(YAML.load_all(io, constructors))
    catch error
        error isa InterruptException && rethrow()
        throw(ArgumentError("expected one valid procedure YAML document: $(sprint(showerror, error))"))
    end
end

function procedure_fields(record, required, optional=(); path="document")
    record isa AbstractDict || throw(ArgumentError("expected a procedure YAML mapping at $path"))
    for field in required
        haskey(record, field) || throw(ArgumentError("missing procedure field '$field' at $path"))
    end
    for field in keys(record)
        field in required || field in optional ||
            throw(ArgumentError("unknown procedure field '$field' at $path"))
    end
end

function procedure_name(text, path="document")
    text isa AbstractString && procedure_identifier(Symbol(text)) ||
        throw(ArgumentError("expected a procedure identifier at $path, got $(repr(text))"))
    return Symbol(text)
end

function procedure_list(value, field)
    value isa AbstractVector || throw(ArgumentError("expected a list for '$field'"))
    return value
end

# Parse data only. The same restricted tree validator is used for YAML, edited
# declarations and procedures created in the current Julia session.
function procedure_fragment(text, path="document")
    text isa Union{Bool,Int,Float64} && return text
    text isa AbstractString || throw(ArgumentError("expected a Julia expression string at $path"))
    value = Meta.parse(text; raise=false)
    (value === nothing || Meta.isexpr(value, :error) || Meta.isexpr(value, :incomplete)) &&
        throw(ArgumentError("invalid procedure expression at $path: $(repr(text))"))
    return value
end

function decode_procedure_call(record, path, version)
    procedure_fields(record, ("step",), ("args", "kwargs"); path)
    if record["step"] isa AbstractDict
        version == 2 || throw(ArgumentError("inline steps require procedure YAML version 2 at $path"))
        procedure_fields(record, ("step",); path)
        inline = record["step"]
        procedure_fields(inline, ("argument", "body"); path="$path.step")
        name = procedure_name(inline["argument"], "$path.step.argument")
        body = procedure_fragment(inline["body"], "$path.step.body")
        return Expr(:macrocall, Symbol("@step"), nothing, Expr(:->, name, Expr(:block, body)))
    end
    entry = Expr(:macrocall, Symbol("@step"), nothing, procedure_name(record["step"], "$path.step"))
    for (i, text) in enumerate(procedure_list(get(record, "args", []), "$path.args"))
        arg = procedure_fragment(text, "$path.args[$i]")
        Meta.isexpr(arg, :(=)) && throw(ArgumentError("put keyword arguments in '$path.kwargs'"))
        push!(entry.args, arg)
    end
    kwargs = get(record, "kwargs", Dict())
    kwargs isa AbstractDict || throw(ArgumentError("expected a '$path.kwargs' mapping"))
    for (key, text) in kwargs
        field = "$path.kwargs.$key"
        push!(entry.args, Expr(:(=), procedure_name(key, field), procedure_fragment(text, field)))
    end
    return entry
end

function decode_procedure_block(value, path, version, remaining, depth)
    statements = procedure_list(value, path)
    depth <= 96 && length(statements) <= remaining[] ||
        throw(ArgumentError("procedure tree exceeds the size or nesting limit at $path"))
    remaining[] -= length(statements)
    entries = [decode_procedure_statement(record, "$path[$index]", version, remaining, depth)
               for (index, record) in enumerate(statements)]
    return Expr(:block, entries...)
end

function decode_procedure_branch(record, path, version, remaining, depth)
    procedure_fields(record, ("if", "then"), ("elseif", "else"); path)
    condition = procedure_fragment(record["if"], "$path.if")
    yes = decode_procedure_block(record["then"], "$path.then", version, remaining, depth + 1)
    clauses = procedure_list(get(record, "elseif", []), "$path.elseif")
    length(clauses) <= min(96 - depth, remaining[]) ||
        throw(ArgumentError("procedure tree exceeds the size or nesting limit at $path.elseif"))
    remaining[] -= length(clauses)
    elseif_entries = map(enumerate(clauses)) do (index, clause)
        at = "$path.elseif[$index]"
        procedure_fields(clause, ("if", "then"); path=at)
        test = procedure_fragment(clause["if"], "$at.if")
        body = decode_procedure_block(clause["then"], "$at.then", version, remaining, depth + index + 1)
        return Expr(:elseif, Expr(:block, test), body)
    end
    tail = haskey(record, "else") ?
        decode_procedure_block(record["else"], "$path.else", version, remaining, depth + length(clauses) + 1) :
        nothing
    for clause in Iterators.reverse(elseif_entries)
        tail === nothing || push!(clause.args, tail)
        tail = clause
    end
    return tail === nothing ? Expr(:if, condition, yes) : Expr(:if, condition, yes, tail)
end

function decode_procedure_statement(record, path, version, remaining, depth)
    record isa AbstractDict ||
        throw(ArgumentError("expected a procedure YAML mapping at $path"))
    if haskey(record, "let")
        procedure_fields(record, ("let", "value"); path)
        lhs = procedure_fragment(record["let"], "$path.let")
        (procedure_identifier(lhs) || Meta.isexpr(lhs, :tuple)) ||
            throw(ArgumentError("expected a local name or tuple of names at $path.let"))
        return Expr(:(=), lhs, procedure_fragment(record["value"], "$path.value"))
    end
    if any(key -> haskey(record, key), ("set", "for", "if"))
        version == 2 || throw(ArgumentError("structured statements require procedure YAML version 2 at $path"))
        if haskey(record, "set")
            procedure_fields(record, ("set", "key", "value"); path)
            target = procedure_name(record["set"], "$path.set")
            key = procedure_fragment(record["key"], "$path.key")
            return Expr(:(=), Expr(:ref, target, key), procedure_fragment(record["value"], "$path.value"))
        elseif haskey(record, "for")
            procedure_fields(record, ("for", "in", "body"); path)
            name = procedure_name(record["for"], "$path.for")
            iterator = procedure_fragment(record["in"], "$path.in")
            body = decode_procedure_block(record["body"], "$path.body", version, remaining, depth + 1)
            return Expr(:for, Expr(:(=), name, iterator), body)
        end
        return decode_procedure_branch(record, path, version, remaining, depth)
    end
    return decode_procedure_call(record, path, version)
end

"""Read and validate a saved procedure declaration without running the procedure."""
function procedure_tree(io::IO)
    record = procedure_document(io)
    procedure_fields(record, ("format", "version", "bindings", "steps"), ("name", "inputs"))
    record["format"] == "sqt-procedure" || throw(ArgumentError("unknown procedure format"))
    version = record["version"]
    version === 1 || version === 2 || throw(ArgumentError("unsupported procedure version"))
    tree = Expr(:macrocall, Symbol("@procedure"), nothing)
    name = haskey(record, "name") ? procedure_name(record["name"]) : nothing
    if haskey(record, "inputs")
        args = map(procedure_name, procedure_list(record["inputs"], "inputs"))
        push!(tree.args, name === nothing ? Expr(:tuple, args...) : Expr(:call, name, args...))
    elseif name !== nothing
        push!(tree.args, name)
    end
    push!(tree.args, decode_procedure_block(record["steps"], "steps", version, Ref(PROCEDURE_TREE_LIMIT), 0))
    expected = map(procedure_name, procedure_list(record["bindings"], "bindings"))
    spec = checked_procedure(tree)
    if spec.required != expected
        # Check the whole first-use list against the earlier builtin sets.
        valid_legacy =
            checked_procedure(tree; builtins=PROCEDURE_PRE_QEYE_BUILTINS).required == expected ||
            (version == 1 &&
             checked_procedure(tree; builtins=PROCEDURE_LEGACY_BUILTINS).required == expected)
        valid_legacy ||
            throw(ArgumentError("declared bindings must match the procedure's external names in first-use order"))
    end
    return spec.tree
end

procedure_tree(path::AbstractString) = open(procedure_tree, path, "r")
procedure_bindings(source::Union{AbstractString,IO}) = procedure_bindings(procedure_tree(source))

"""
    load_procedure(path_or_io; bindings=(;))

Read one YAML procedure. Supply the external values named by
`procedure_bindings(path)` explicitly. Only provide trusted bindings.
"""
load_procedure(source::Union{AbstractString,IO}; bindings=(;)) =
    load_procedure(procedure_tree(source); bindings)

procedure_text(value) = sprint(Base.show_unquoted, value)

encode_procedure_block(block) = map(encode_procedure_statement, block.args)

function encode_procedure_branch(entry)
    condition, yes = entry.args
    record = OrderedDict{String,Any}("if" => procedure_text(condition),
                                    "then" => encode_procedure_block(yes))
    tail = length(entry.args) == 3 ? last(entry.args) : nothing
    clauses = OrderedDict{String,Any}[]
    while Meta.isexpr(tail, :elseif)
        yes = tail.args[2]
        push!(clauses, OrderedDict{String,Any}("if" => procedure_text(procedure_condition(tail)),
                                              "then" => encode_procedure_block(yes)))
        tail = length(tail.args) == 3 ? last(tail.args) : nothing
    end
    isempty(clauses) || (record["elseif"] = clauses)
    tail === nothing || (record["else"] = encode_procedure_block(tail))
    return record
end

function encode_procedure_statement(entry)
    kind = procedure_statement(entry)
    if kind === :assign
        lhs, rhs = entry.args
        return OrderedDict("let" => procedure_text(lhs), "value" => procedure_text(rhs))
    elseif kind === :set
        lhs, rhs = entry.args
        name, key = lhs.args
        return OrderedDict("set" => string(name), "key" => procedure_text(key),
                           "value" => procedure_text(rhs))
    elseif kind === :loop
        header, body = entry.args
        name, iterator = header.args
        return OrderedDict{String,Any}("for" => string(name), "in" => procedure_text(iterator),
                                      "body" => encode_procedure_block(body))
    elseif kind === :branch
        return encode_procedure_branch(entry)
    end
    return encode_procedure_call(entry)
end

function encode_procedure_call(entry)
    inline = procedure_inline_step(entry)
    if inline !== nothing
        name, body = inline
        return OrderedDict("step" => OrderedDict("argument" => string(name), "body" => procedure_text(body)))
    end
    record = OrderedDict{String,Any}("step" => string(entry.args[3]))
    args, kwargs = String[], OrderedDict{String,String}()
    for arg in entry.args[4:end]
        if Meta.isexpr(arg, :(=))
            key, value = arg.args
            kwargs[string(key)] = procedure_text(value)
        else
            isempty(kwargs) || throw(ArgumentError("place positional arguments before keywords"))
            push!(args, procedure_text(arg))
        end
    end
    isempty(args) || (record["args"] = args)
    isempty(kwargs) || (record["kwargs"] = kwargs)
    return record
end

"""
    save_procedure(path_or_io, procedure_or_tree)

Save an ordered YAML declaration. It contains the expressions and the names
of their external bindings. Bindings and runtime values stay with the caller.
Straight-line procedures with named steps use version 1. Procedures with
structured control flow, local dictionary writes or inline steps use version 2.
Validate the entire round trip before opening a destination file.
"""
function save_procedure(destination::Union{AbstractString,IO}, source::Union{StoredProcedure,Expr})
    spec = checked_procedure(source isa Expr ? source : procedure_tree(source))
    tree = spec.tree
    body = last(tree.args)
    version = all(body.args) do entry
        kind = procedure_statement(entry)
        kind === :assign || (kind === :step && procedure_inline_step(entry) === nothing)
    end ? 1 : 2
    record = OrderedDict{String,Any}("format" => "sqt-procedure", "version" => version)
    if length(tree.args) == 4
        header = tree.args[3]
        name, inputs = procedure_signature(header)
        name === nothing || (record["name"] = string(name))
        header isa Expr && (record["inputs"] = string.(collect(inputs)))
    end
    record["bindings"] = string.(spec.required)
    record["steps"] = encode_procedure_block(body)
    text = YAML.yaml(record)
    isequal(procedure_tree(IOBuffer(text)), tree) ||
        throw(ArgumentError("the procedure cannot be represented faithfully in YAML"))
    write(destination, text)
    return destination
end
