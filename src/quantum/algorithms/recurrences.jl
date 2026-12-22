closure_scalar_relations(ctx) = Relations()

function closure_pivot_nonzero(ctx, value)
    closure_proof_exact(value) || return false
    relations = closure_scalar_relations(ctx)
    if value isa Complex
        return closure_pivot_nonzero(ctx, real(value)) || closure_pivot_nonzero(ctx, imag(value))
    end
    return exact_scalar_nonzero(value, relations) === Established
end

function closure_action_divide(ctx, numerator, denominator)
    closure_proof_exact(numerator) && closure_pivot_nonzero(ctx, denominator) || return nothing
    iszero(numerator) && return 0
    isone(denominator) && return numerator
    isequal(denominator, -1) && return closure_scalar(ctx, -closure_widen(numerator))
    left, right = closure_widen(numerator), closure_widen(denominator)
    value = if left isa Union{Integer,Rational} && right isa Union{Integer,Rational}
        (left // 1) / (right // 1)
    elseif right isa Union{Integer,Rational}
        left * inv(right // 1)
    elseif denominator isa Complex
        norm = closure_scalar(ctx, real(right)^2 + imag(right)^2)
        a, b = reim(left * conj(right))
        re = closure_action_divide(ctx, a, norm)
        im = closure_action_divide(ctx, b, norm)
        (re === nothing || im === nothing) && return nothing
        complex(re, im)
    else
        left / right
    end
    relations = closure_scalar_relations(ctx)
    result = closure_scalar(ctx, value)
    closure_proof_exact(result) && isempty(domain_conditions(result, relations)) || return nothing
    return result
end

function closure_action_sqrt(ctx, value)
    closure_proof_exact(value) && !(value isa Complex) || return nothing
    relations = closure_scalar_relations(ctx)
    exact_scalar_nonnegative(value, relations) === Established || return nothing
    return closure_scalar_function(ctx, sqrt, value)
end

# Solve [basis...] * coefficients = target. Pivot rows are selected only when
# their nonzero status is established in the active scalar relations.
function closure_dependence(ctx, basis, target, charge!)
    n, m = length(basis), length(target)
    all(closure_proof_exact, target) && all(v -> all(closure_proof_exact, v), basis) || return nothing
    all(iszero, target) && return Number[0 for _ in basis]
    n <= m || return nothing
    for _ in 1:n+1
        charge!(m)
    end
    work = Number[closure_widen(col[i]) for i in 1:m, col in (basis..., target)]
    for j in 1:n
        offset = findfirst(i -> closure_pivot_nonzero(ctx, work[i, j]), j:m)
        offset === nothing && return nothing
        row = j + offset - 1
        if row != j
            work[j, :], work[row, :] = work[row, :], work[j, :]
        end
        denominator = work[j, j]
        charge!(n + 2 - j)
        for k in j+1:n+1
            entry = closure_action_divide(ctx, work[j, k], denominator)
            entry === nothing && return nothing
            work[j, k] = entry
        end
        work[j, j] = 1
        for i in 1:m
            (i == j || iszero(work[i, j])) && continue
            charge!(n + 2 - j)
            multiplier = work[i, j]
            for k in j+1:n+1
                work[i, k] = closure_scalar(ctx, work[i, k] - multiplier * work[j, k])
            end
            work[i, j] = 0
        end
    end
    all(iszero, @view work[n+1:end, end]) || return nothing
    result = work[1:n, end]
    for (i, value) in enumerate(target)
        residual = closure_widen(value)
        charge!(n)
        for (coeff, vector) in zip(result, basis)
            residual = closure_scalar(ctx, residual - coeff * closure_widen(vector[i]))
        end
        iszero(residual) || return nothing
    end
    return result
end

closure_chain_exact(ctx, expr) = true

function closure_chain_search(ctx, S, A, charge_step!, charge!; max_depth=8)
    closure_chain_exact(ctx, S) && closure_chain_exact(ctx, A) || return nothing
    operators = typeof(A)[A]
    columns = Dict{Any,Number}[]
    keys_in_order = Any[]
    known = Set{Any}()
    # Direct recurrences are a bounded fallback. The word search remains
    # responsible for general closures and their public order.
    for _ in 1:max_depth
        terms = closure_terms(ctx, last(operators))
        charge!(length(terms))
        column = Dict{Any,Number}()
        for (value, key) in terms
            closure_proof_exact(value) || return nothing
            column[key] = closure_add(ctx, get(column, key, 0), value)
            if !(key in known)
                push!(known, key)
                push!(keys_in_order, key)
            end
        end
        push!(columns, column)
        charge_step!()
        image = closure_bracket(ctx, S, last(operators))
        terms = closure_terms(ctx, image)
        charge!(length(terms))
        weights = Dict{Any,Number}()
        for (value, key) in terms
            closure_proof_exact(value) || return nothing
            weights[key] = closure_add(ctx, get(weights, key, 0), value)
        end
        if all(key -> iszero(weights[key]) || key in known, keys(weights))
            n = length(operators)
            for _ in 1:n+1
                charge!(length(keys_in_order))
            end
            vectors = [Number[get(col, key, 0) for key in keys_in_order] for col in columns]
            target = Number[get(weights, key, 0) for key in keys_in_order]
            coefficients = closure_dependence(ctx, vectors, target, charge!)
            if coefficients !== nothing
                coefficients = map(closure_narrow, coefficients)
                reconstructed = closure_reconstruct(ctx, operators, coefficients)
                closure_equivalent(ctx, image, reconstructed) || return nothing
                for _ in 1:n
                    charge!(n)
                end
                # A is the first basis operator and each earlier column is
                # the exact bracket stored as the next basis operator.
                matrix = Number[i == j+1 ? 1 : 0 for i in 1:n, j in 1:n]
                matrix[:, n] = coefficients
                initial = Number[i == 1 ? 1 : 0 for i in 1:n]
                return CommutatorClosureResult(:closed, Tuple(operators), matrix, initial, nothing)
            end
        end
        push!(operators, image)
    end
    return nothing
end
