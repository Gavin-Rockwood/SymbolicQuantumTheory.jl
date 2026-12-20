import SymbolicUtils

"""
    symbolic_rewrite_once(value, rule::SymbolicUtils.Rule, [relations]; premise)

Apply at most one accepted rule, trying the root before its ordered operands.
The optional predicate `premise(term, relations)` must hold before invoking a
rule. Rebuilding uses the typed core constructors and checks scope conditions.
"""
function symbolic_rewrite_once(value::CoreTerm, rule::SymbolicUtils.Rule,
                               relations::Relations=Relations(); premise=(term, relations) -> true)
    return apply_symbolic_rule(value, rule, relations, premise)
end

apply_symbolic_rule(value, rule, relations, premise) = value

function apply_symbolic_rule(value::CoreTerm, rule, relations, premise)
    if all(condition -> condition_status(condition, relations) === Established,
           domain_requirements(value)) && premise(value, relations)
        replacement = apply_symbolic_candidate(rule, value)
        if replacement !== nothing && !isequal(value, replacement) &&
           valid_symbolic_replacement(value, replacement, relations)
            return replacement
        end
    end
    TermInterface.iscall(value) || return value
    arguments = TermInterface.arguments(value)
    for (index, argument) in pairs(arguments)
        replacement = apply_symbolic_rule(argument, rule, relations, premise)
        replacement === argument && continue
        changed = Base.setindex(arguments, replacement, index)
        result = try
            rebuild_expression(value, changed, relations)
        catch error
            error isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
            continue
        end
        valid_symbolic_replacement(value, result, relations) && return result
    end
    return value
end

function apply_symbolic_candidate(rule, value)
    try
        return rule(value)
    catch error
        # SymbolicUtils wraps exceptions from the consequent. The original
        # exception remains immediately below its wrapper on Julia's stack.
        error isa SymbolicUtils.RuleRewriteError || rethrow()
        errors = current_exceptions(; backtrace=false)
        length(errors) >= 2 || rethrow()
        cause = errors[end - 1].exception
        cause isa Union{ArgumentError,DimensionMismatch,DomainError} || rethrow()
        return nothing
    end
end
