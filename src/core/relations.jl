"""A property or domain condition asserted for a particular subject."""
struct Assumption
    subject
    property::Property

    function Assumption(subject, property::Property)
        check_relation_data(subject)
        return new(subject, property)
    end
end

# Backends can certify their own stable symbolic expressions.
check_relation_data(value) = check_defining_data(value)

"""A symmetric equality between comparable expressions."""
struct Equation
    left
    right

    function Equation(left, right)
        check_relation_data(left)
        check_relation_data(right)
        comparable(left, right) ||
            throw(DimensionMismatch("an equation must compare expressions with compatible spaces"))
        return new(left, right)
    end
end

comparable(left, right) = typeof(left) === typeof(right)
comparable(::Union{Map,Point}, right) = false
comparable(left, ::Union{Map,Point}) = false
comparable(::Union{Map,Point}, ::Union{Map,Point}) = false
comparable(left::Map, right::Map) = same_endpoints(left.space, right.space)
comparable(left::Point, right::Point) =
    belongs(left, right.space) || belongs(right, left.space)
comparable(left::Point, right::Number) =
    is_scalar_field(left.space) && belongs(right, left.space)
comparable(left::Number, right::Point) = comparable(right, left)

"""One directed transformation with explicit premises."""
struct RewriteRule
    from
    to
    premises::Tuple{Vararg{Assumption}}

    function RewriteRule(from, to; premises::Tuple{Vararg{Assumption}}=())
        check_relation_data(from)
        check_relation_data(to)
        comparable(from, to) ||
            throw(DimensionMismatch("a rewrite must preserve compatible spaces"))
        return new(from, to, unique_declarations(premises))
    end
end

"""
An immutable collection of local assumptions, symmetric equations and directed rules.

`Relations(positive=(x, y))` adds both `Nonnegative()` and `Nonzero()` assumptions
for each real scalar in the tuple. Broadcasting shares one set of facts
across every element, as in `simplify.(expressions, facts; expand=true)`.
"""
struct Relations
    assumptions::Tuple{Vararg{Assumption}}
    equations::Tuple{Vararg{Equation}}
    rules::Tuple{Vararg{RewriteRule}}

    function Relations(; assumptions::Tuple{Vararg{Assumption}}=(),
                       equations::Tuple{Vararg{Equation}}=(),
                       rules::Tuple{Vararg{RewriteRule}}=(),
                       positive=())
        positive isa Tuple || throw(ArgumentError("positive must be a tuple of real scalars"))
        if !isempty(positive)
            properties = Tuple(Iterators.flatten(map(strictly_positive_assumptions, positive)))
            assumptions = (assumptions..., properties...)
        end
        return new(unique_declarations(assumptions), unique_declarations(equations),
                   unique_declarations(rules))
    end
end

Base.broadcastable(relations::Relations) = Ref(relations)

function strictly_positive_assumptions(value)
    value isa Real && !(value isa Bool) && real_scalar_status(value) === Established ||
        throw(ArgumentError("positive requires real scalar values or expressions"))
    literal = scalar_raw(value)
    if literal isa Number
        literal isa Real && !(literal isa Bool) && isfinite(literal) && literal > 0 ||
            throw(ArgumentError("positive requires strictly positive finite real literals"))
    end
    return (Assumption(value, Nonnegative()), Assumption(value, Nonzero()))
end

assumption_identity(entry::Assumption) = (entry.subject, entry.property)
rule_identity(entry::RewriteRule) = (entry.from, entry.to, declaration_set(entry.premises))
relations_identity(relations::Relations) =
    (declaration_set(relations.assumptions), declaration_set(relations.equations),
     declaration_set(relations.rules))

Base.isequal(left::Assumption, right::Assumption) =
    isequal(assumption_identity(left), assumption_identity(right))

Base.isequal(left::Equation, right::Equation) =
    (isequal(left.left, right.left) && isequal(left.right, right.right)) ||
    (isequal(left.left, right.right) && isequal(left.right, right.left))

Base.isequal(left::RewriteRule, right::RewriteRule) =
    isequal(rule_identity(left), rule_identity(right))

Base.isequal(left::Relations, right::Relations) =
    isequal(relations_identity(left), relations_identity(right))

Base.:(==)(left::Assumption, right::Assumption) = isequal(left, right)
Base.:(==)(left::Equation, right::Equation) = isequal(left, right)
Base.:(==)(left::RewriteRule, right::RewriteRule) = isequal(left, right)
Base.:(==)(left::Relations, right::Relations) = isequal(left, right)

Base.hash(entry::Assumption, seed::UInt) = hash(assumption_identity(entry), hash(Assumption, seed))
Base.hash(entry::Equation, seed::UInt) =
    hash((Equation, hash(entry.left) ⊻ hash(entry.right)), seed)
Base.hash(entry::RewriteRule, seed::UInt) = hash(rule_identity(entry), hash(RewriteRule, seed))
Base.hash(relations::Relations, seed::UInt) = hash(relations_identity(relations), hash(Relations, seed))

"""Return a collection with the supplied local entries added."""
function extend(relations::Relations, entries::Union{Assumption,Equation,RewriteRule}...;
                assumptions=(), equations=(), rules=())
    added = Relations(
        assumptions=(assumptions..., filter(entry -> entry isa Assumption, entries)...),
        equations=(equations..., filter(entry -> entry isa Equation, entries)...),
        rules=(rules..., filter(entry -> entry isa RewriteRule, entries)...),
    )
    return union(relations, added)
end

Base.union(left::Relations, right::Relations) =
    Relations(assumptions=(left.assumptions..., right.assumptions...),
              equations=(left.equations..., right.equations...),
              rules=(left.rules..., right.rules...))

assumes(relations::Relations, subject, property::Property) =
    any(entry -> isequal(entry.subject, subject) && isequal(entry.property, property),
        relations.assumptions)
