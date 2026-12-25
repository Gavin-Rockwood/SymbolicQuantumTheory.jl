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

function procedure_fields(record, required, optional=())
    record isa AbstractDict || throw(ArgumentError("expected a procedure YAML mapping"))
    for field in required
        haskey(record, field) || throw(ArgumentError("missing procedure field '$field'"))
    end
    for field in keys(record)
        field in required || field in optional ||
            throw(ArgumentError("unknown procedure field '$field'"))
    end
end

function procedure_name(text)
    text isa AbstractString && procedure_identifier(Symbol(text)) ||
        throw(ArgumentError("expected a procedure identifier, got $(repr(text))"))
    return Symbol(text)
end

function procedure_list(value, field)
    value isa AbstractVector || throw(ArgumentError("expected a list for '$field'"))
    return value
end

# Parse data only. The same restricted tree validator is used for YAML, edited
# declarations and procedures created in the current Julia session.
function procedure_fragment(text)
    text isa Union{Bool,Int,Float64} && return text
    text isa AbstractString || throw(ArgumentError("expected a Julia expression string"))
    value = Meta.parse(text; raise=false)
    (value === nothing || Meta.isexpr(value, :error) || Meta.isexpr(value, :incomplete)) &&
        throw(ArgumentError("invalid procedure expression $(repr(text))"))
    return value
end

function decode_procedure_step(record)
    if record isa AbstractDict && haskey(record, "let")
        procedure_fields(record, ("let", "value"))
        return Expr(:(=), procedure_fragment(record["let"]), procedure_fragment(record["value"]))
    end
    procedure_fields(record, ("step",), ("args", "kwargs"))
    entry = Expr(:macrocall, Symbol("@step"), nothing, procedure_name(record["step"]))
    for text in procedure_list(get(record, "args", []), "args")
        arg = procedure_fragment(text)
        Meta.isexpr(arg, :(=)) && throw(ArgumentError("put keyword arguments in 'kwargs'"))
        push!(entry.args, arg)
    end
    kwargs = get(record, "kwargs", Dict())
    kwargs isa AbstractDict || throw(ArgumentError("expected a 'kwargs' mapping"))
    for (key, text) in kwargs
        push!(entry.args, Expr(:(=), procedure_name(key), procedure_fragment(text)))
    end
    return entry
end

"""Read and validate a saved procedure declaration without running the procedure."""
function procedure_tree(io::IO)
    record = procedure_document(io)
    procedure_fields(record, ("format", "version", "bindings", "steps"), ("name", "inputs"))
    record["format"] == "sqt-procedure" || throw(ArgumentError("unknown procedure format"))
    record["version"] === 1 || throw(ArgumentError("unsupported procedure version"))
    tree = Expr(:macrocall, Symbol("@procedure"), nothing)
    name = haskey(record, "name") ? procedure_name(record["name"]) : nothing
    if haskey(record, "inputs")
        args = map(procedure_name, procedure_list(record["inputs"], "inputs"))
        push!(tree.args, name === nothing ? Expr(:tuple, args...) : Expr(:call, name, args...))
    elseif name !== nothing
        push!(tree.args, name)
    end
    steps = procedure_list(record["steps"], "steps")
    push!(tree.args, Expr(:block, map(decode_procedure_step, steps)...))
    expected = map(procedure_name, procedure_list(record["bindings"], "bindings"))
    if procedure_bindings(tree) != expected
        # Older files listed the evolution operations as external names.
        # Validate that entire list before replay uses the trusted operations.
        legacy = checked_procedure(tree; builtins=PROCEDURE_LEGACY_BUILTINS)
        legacy.required == expected ||
            throw(ArgumentError("declared bindings must match the procedure's external names in first-use order"))
    end
    return tree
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

function encode_procedure_step(entry)
    if Meta.isexpr(entry, :(=))
        lhs, rhs = entry.args
        return OrderedDict("let" => procedure_text(lhs), "value" => procedure_text(rhs))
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
Validate the entire round trip before opening a destination file.
"""
function save_procedure(destination::Union{AbstractString,IO}, source::Union{StoredProcedure,Expr})
    spec = checked_procedure(source isa Expr ? source : procedure_tree(source))
    tree = spec.tree
    record = OrderedDict{String,Any}("format" => "sqt-procedure", "version" => 1)
    if length(tree.args) == 4
        header = tree.args[3]
        name, inputs = procedure_signature(header)
        name === nothing || (record["name"] = string(name))
        header isa Expr && (record["inputs"] = string.(collect(inputs)))
    end
    record["bindings"] = string.(spec.required)
    record["steps"] = map(encode_procedure_step, last(tree.args).args)
    text = YAML.yaml(record)
    isequal(procedure_tree(IOBuffer(text)), tree) ||
        throw(ArgumentError("the procedure cannot be represented faithfully in YAML"))
    write(destination, text)
    return destination
end
