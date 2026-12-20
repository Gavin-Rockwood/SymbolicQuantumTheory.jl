"""A mathematical interpretation for quantum expressions."""
abstract type QuantumFormalism end

"""
    expression_metadata(::Type{F}, method, arguments)

Derive private expression metadata for formalism `F` from the operation
and operands. Formalisms that omit this method get `nothing`.
"""
expression_metadata(::Type{<:QuantumFormalism}, method, arguments) = nothing

# Resolve module bindings without evaluating user expressions or invoking getproperty.
function formalism_binding(caller::Module, reference)
    if reference isa Symbol
        isdefined(caller, reference) ||
            throw(ArgumentError("undefined formalism binding $reference"))
        return getfield(caller, reference)
    elseif reference isa Expr && reference.head === :. && length(reference.args) == 2
        parent, field = reference.args
        field isa QuoteNode && field.value isa Symbol ||
            throw(ArgumentError("a formalism selector expects a module binding"))
        namespace = formalism_binding(caller, parent)
        namespace isa Module ||
            throw(ArgumentError("a qualified formalism selector expects a module"))
        return formalism_binding(namespace, field.value)
    end
    throw(ArgumentError("a formalism selector expects a type name or qualified type name"))
end

function quantum_algebra_declaration(caller, name, arguments, default, default_section)
    header_selector = name isa Expr && name.head === :curly
    if header_selector
        length(name.args) == 2 ||
            throw(ArgumentError("@algebra expects exactly one formalism in braces"))
        name, reference = name.args
    end
    name isa Symbol || throw(ArgumentError("@algebra expects a binding name"))
    sections = algebra_macro_sections(arguments)
    selectors = findall(sections) do section
        section isa Expr && section.head === :macrocall && first(section.args) === Symbol("@formalism")
    end
    length(selectors) + header_selector <= 1 ||
        throw(ArgumentError("@algebra accepts only one formalism selector"))

    if !isempty(selectors)
        selector = splice!(sections, only(selectors))
        length(selector.args) == 3 ||
            throw(ArgumentError("@formalism expects exactly one type name"))
        reference = last(selector.args)
        arguments = (arguments[1:end-1]..., Expr(:block, sections...))
    elseif !header_selector
        return any(default_section, sections) ?
            quantum_algebra_macro(default, caller, name, arguments...) :
            rule_algebra_macro(name, arguments...)
    end

    formalism = formalism_binding(caller, reference)
    formalism isa Type && formalism <: QuantumFormalism && isconcretetype(formalism) ||
        throw(ArgumentError("@algebra requires a concrete QuantumFormalism type"))
    return quantum_algebra_macro(formalism, caller, name, arguments...)
end

"""
    quantum_algebra_macro(::Type{F}, caller::Module, name::Symbol, [space,] body)

Extend this method to parse declarations for a concrete `QuantumFormalism` type.
The selector has already been resolved and removed from the syntax. Return a
macro expansion that binds `name`, escaping the caller's syntax as appropriate.
"""
function quantum_algebra_macro(formalism::Type{<:QuantumFormalism}, arguments...)
    throw(ArgumentError("no @algebra declaration parser is defined for $formalism"))
end
