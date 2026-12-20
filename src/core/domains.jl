@enum ConditionStatus Established Contradicted Unresolved

"""Declare the negation of a property."""
Not(property::Property) = property.predicate === :not && length(property.parameters) == 1 &&
                           only(property.parameters) isa Property ?
                           only(property.parameters) : Property(:not, property)

satisfies(value, property::Property) = false
hasprop(value, property::Property) = false

function satisfies(value, property::Property, relations::Relations)
    return assumes(relations, value, property) || satisfies(value, property)
end

function satisfies(space::Space, property::Property, relations::Relations)
    return assumes(relations, space, property) || hasprop(space, property) ||
           (isequal(property, AbelianGroup()) && !isempty(vector_structures(space))) ||
           analytic_space_guarantee(space, property, relations)
end

function satisfies(point::Point, property::Property, relations::Relations)
    return assumes(relations, point, property) || hasprop(point, property) ||
           (isequal(property, Nonnegative()) && real_nonnegative_value(point, relations))
end

function satisfies(map::Map, property::Property, relations::Relations)
    property.predicate === :bounded && return satisfies_bounded(map, property, relations)
    field = linear_property_field(property)
    field === nothing || linear_endpoints(map, field) || return false
    (assumes(relations, map, property) || satisfies(map, property)) && return true
    operator_satisfies(map, property, relations) && return true
    if field !== nothing &&
       any(choice -> map_field_extends(map, choice, field), linearity_fields(map, relations))
        return true
    end
    map.method === (∘) || return false
    ordered = composition_factors(map)
    isempty(ordered) && return false
    if length(ordered) == 1
        return satisfies(only(ordered), property, relations)
    end
    propagates_property(property) || return false
    if !any(entry -> entry.subject isa Map && entry.subject.method === (∘), relations.assumptions)
        return all(factor -> satisfies(factor, property, relations), ordered)
    end
    prefix = first(ordered)
    established = satisfies(prefix, property, relations)
    for factor in @view ordered[2:end]
        prefix = prefix ∘ factor
        established = (established && satisfies(factor, property, relations)) ||
                      assumes(relations, prefix, property) ||
                      (field !== nothing && any(choice -> map_field_extends(prefix, choice, field),
                                                linearity_fields(prefix, relations)))
    end
    return established
end

intrinsic_condition_status(subject, property::Property) = Unresolved
intrinsic_condition_status(subject, property::Property, relations::Relations) =
    intrinsic_condition_status(subject, property)
scoped_condition_status(subject, property::Property, relations::Relations) = Unresolved

function membership_requirement(property::Property)
    return property.predicate === :belongs && length(property.parameters) == 1 &&
           only(property.parameters) isa AbstractSpace
end

function incompatible_membership(subject, space::AbstractSpace)
    is_function_space(space) || return false
    subject isa Point && return true
    return subject isa Map && !same_endpoints(subject.space, space)
end

"""Check a domain condition against defining facts and the supplied local relations."""
function condition_status(condition::Assumption, relations::Relations=Relations())
    subject, property = condition.subject, condition.property
    opposite = Not(property)
    intrinsic = intrinsic_condition_status(subject, property, relations)
    opposite_intrinsic = intrinsic_condition_status(subject, opposite, relations)
    intrinsic === Contradicted && return Contradicted
    opposite_intrinsic === Established && return Contradicted
    (intrinsic === Established || opposite_intrinsic === Contradicted) && return Established
    if membership_requirement(opposite)
        target = only(opposite.parameters)
        incompatible_membership(subject, target) && return Established
        belongs(subject, target) && return Contradicted
    end
    satisfies(subject, opposite, relations) && return Contradicted
    if membership_requirement(property) &&
       incompatible_membership(subject, only(property.parameters))
        return Contradicted
    end
    if membership_requirement(property) &&
       membership_evidence(subject, only(property.parameters), relations)
        return Established
    end
    satisfies(subject, property, relations) && return Established
    scoped = scoped_condition_status(subject, property, relations)
    scoped === Unresolved || return scoped
    opposite_scoped = scoped_condition_status(subject, opposite, relations)
    opposite_scoped === Established && return Contradicted
    opposite_scoped === Contradicted && return Established
    return Unresolved
end

belongs(subject, space::AbstractSpace, relations::Relations) =
    condition_status(Assumption(subject, Membership(space)), relations) === Established

expression_operands(value) = ()
expression_operands(value::Union{Map,Point}) = value.method === identity ? () : value.arguments

operation_requirements(method, arguments::Tuple) = ()
operation_requirements(method, arguments::Tuple, space::AbstractSpace) =
    operation_requirements(method, arguments)
own_domain_requirements(value) = ()
function own_domain_requirements(value::Union{Map,Point})
    # Some constructed operations recover a requirement by evaluating an
    # operand. Keep that open dispatch outside the domain traversal's inference.
    operation = Base.inferencebarrier(operation_requirements)
    return operation(value.method, value.arguments, value.space)::Tuple
end

operation_requirements(::typeof(evaluate), arguments::Tuple) =
    (Assumption(arguments[2], Membership(domain(arguments[1]))),)

"""Recover the domain requirements from an expression and its operands."""
function domain_requirements(value)
    requirements = Assumption[]
    pending = Any[value]
    while !isempty(pending)
        current = pop!(pending)
        append!(requirements, own_domain_requirements(current))
        append!(pending, reverse(expression_operands(current)))
    end
    return Tuple(unique(requirements))
end

"""
Return the unresolved domain requirements under the supplied local relations.
Raise an `ArgumentError` if a requirement is contradicted.
"""
function domain_conditions(value, relations::Relations=Relations())
    return filter(domain_requirements(value)) do condition
        status = condition_status(condition, relations)
        status === Contradicted && throw(ArgumentError("a domain requirement is contradicted"))
        return status === Unresolved
    end
end

function Base.show(io::IO, condition::Assumption)
    subject, property = condition.subject, condition.property
    equal_to = equality_target(property)
    if membership_requirement(property)
        show(io, subject)
        print(io, " ∈ ")
        show(io, only(property.parameters))
    elseif equal_to !== nothing
        show(io, subject)
        print(io, " = ")
        show(io, equal_to)
    else
        print(io, property.predicate, '(')
        show(io, subject)
        for parameter in property.parameters
            print(io, ", ")
            show(io, parameter)
        end
        print(io, ')')
    end
end
