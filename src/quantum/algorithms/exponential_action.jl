closure_scalar(ctx, value) = value
closure_action_charge!(ctx, count) = nothing
closure_scalar_function(ctx, f, value) = exact_scalar_call(f, value)

closure_proof_exact(value::AbstractFloat) = false
closure_proof_exact(value::Complex) = closure_proof_exact(real(value)) && closure_proof_exact(imag(value))
closure_proof_exact(value::Symbolics.Num) = closure_proof_exact(scalar_raw(value))
function closure_proof_exact(value::SymbolicUtils.BasicSymbolic)
    raw = scalar_raw(value)
    raw === value || return closure_proof_exact(raw)
    return !SymbolicUtils.iscall(value) || all(closure_proof_exact, SymbolicUtils.arguments(value))
end
closure_proof_exact(value) = true

closure_widen(value::Union{Integer,Rational}) = big(value)
closure_widen(value::Complex) = complex(closure_widen(real(value)), closure_widen(imag(value)))
closure_widen(value) = value

function closure_narrow(value::BigInt)
    typemin(Int) <= value <= typemax(Int) || throw(ClosureStop(:unsupported_form))
    return Int(value)
end
function closure_narrow(value::Rational{BigInt})
    num = closure_narrow(numerator(value))
    den = closure_narrow(denominator(value))
    return isone(den) ? num : num // den
end
closure_narrow(value::Complex) = complex(closure_narrow(real(value)), closure_narrow(imag(value)))
closure_narrow(value) = value

function closure_proof_value(value)
    closure_proof_exact(value) || throw(ClosureStop(:unsupported_form))
    return closure_widen(value)
end

# Each block gets its own scalar action. Connectivity is undirected so an
# off-diagonal entry can never couple two separately evaluated blocks.
function closure_blocks(matrix)
    n = size(matrix, 1)
    visited = falses(n)
    blocks = Vector{Int}[]
    for i in 1:n
        visited[i] && continue
        block = [i]
        visited[i] = true
        for j in block
            for k in 1:n
                if !visited[k] && (!iszero(matrix[k, j]) || !iszero(matrix[j, k]))
                    visited[k] = true
                    push!(block, k)
                end
            end
        end
        push!(blocks, block)
    end
    return blocks
end

function closure_action_multiply(ctx, matrix, coordinates, charge!)
    image = Number[0 for _ in coordinates]
    for j in eachindex(coordinates)
        iszero(coordinates[j]) && continue
        for i in eachindex(image)
            iszero(matrix[i, j]) && continue
            charge!(1)
            image[i] = closure_proof_value(closure_add(ctx, image[i], matrix[i, j] * coordinates[j]))
        end
    end
    return image
end

function closure_terminating_action(ctx, matrix, coordinates, charge!)
    term = coordinates
    result = copy(coordinates)
    # The kernel chain of a block of dimension n stabilizes within n steps.
    # Scaling each term as we go avoids fixed-width factorial overflow.
    for order in eachindex(coordinates)
        term = closure_action_multiply(ctx, matrix, term, charge!)
        all(iszero, term) && return result
        term = Number[closure_proof_value(closure_scalar(ctx, x * (1 // order))) for x in term]
        result = Number[closure_add(ctx, x, y) for (x, y) in zip(result, term)]
    end
    return nothing
end

function closure_rotation_weight(ctx, value, scale)
    iszero(value) && return 0
    isequal(value, scale) && return 1
    isequal(value, -scale) && return -1
    for weight in (1, -1, 1//2, -1//2, 2, -2)
        iszero(closure_proof_value(closure_scalar(ctx, value - weight * scale))) && return weight
    end
    return nothing
end

# Use the written sign of a scale, without making a sign assumption
# about symbolic variables.
function closure_negative_scale(value)
    raw = scalar_raw(value)
    raw isa Union{Integer,Rational} && return raw < 0
    scalar_call_is(raw, -) && return length(SymbolicUtils.arguments(raw)) == 1
    scalar_call_is(raw, *) || return false
    return isodd(count(SymbolicUtils.arguments(raw)) do argument
        literal = scalar_raw(argument)
        literal isa Union{Integer,Rational} && literal < 0
    end)
end

function closure_rotation_pair(ctx, scale, coordinates)
    negative = closure_negative_scale(scale)
    angle = closure_narrow(negative ? -scale : scale)
    cosine = closure_scalar_function(ctx, cos, angle)
    sine = closure_scalar_function(ctx, sin, angle)
    negative && (sine = -sine)
    x, y = coordinates
    # J = [0 -1; 1 0] satisfies J² = -I.
    return Number[closure_add(ctx, cosine * x, -sine * y),
                  closure_add(ctx, sine * x, cosine * y)]
end

function closure_rotation_action(ctx, matrix, coordinates, charge!)
    # This finite set of candidates covers direct rotation pairs and the
    # exchange block, whose entries include both the angle and half the angle.
    # All candidates are verified by multiplication, including at zero scale.
    entries = unique(closure_negative_scale(x) ? -x : x for x in matrix if !iszero(x))
    scales = unique([entries; 2 .* entries])
    for scale in scales
        charge!(count(x -> !iszero(x), matrix))
        weights = map(value -> closure_rotation_weight(ctx, value, scale), matrix)
        any(isnothing, weights) && continue
        first = closure_action_multiply(ctx, weights, coordinates, charge!)
        second = closure_action_multiply(ctx, weights, first, charge!)
        third = closure_action_multiply(ctx, weights, second, charge!)
        all(iszero(closure_proof_value(closure_add(ctx, x, y))) for (x, y) in zip(first, third)) || continue

        # J³a = -Ja gives the invariant components a + J²a and -J²a.
        # The former is constant and the latter rotates into Ja.
        sine = closure_scalar_function(ctx, sin, closure_narrow(scale))
        cosine = closure_scalar_function(ctx, cos, closure_narrow(scale))
        return Number[closure_add(ctx, closure_add(ctx, a, (1 - cosine) * v), sine * u)
                      for (a, u, v) in zip(coordinates, first, second)]
    end
    return nothing
end

function closure_exponential_action(ctx, closure::CommutatorClosureResult; max_terms=4096)
    closure.status === :closed || return nothing
    remaining = max_terms
    function charge!(count)
        count <= remaining || throw(ClosureStop(:max_terms))
        closure_action_charge!(ctx, count)
        remaining -= count
        return nothing
    end
    matrix, coordinates = closure.matrix, closure.coordinates
    result = Number[coordinates...]
    try
        charge!(length(matrix))
        for block in closure_blocks(matrix)
            input = coordinates[block]
            all(iszero, input) && continue
            if length(block) == 1
                i = only(block)
                value = closure_scalar_function(ctx, exp, matrix[i, i])
                result[i] = closure_scalar(ctx, value * coordinates[i])
                continue
            end
            submatrix = map(closure_proof_value, matrix[block, block])
            exact_input = map(closure_proof_value, input)
            action = if length(block) == 2
                closure_two_dimensional_action(ctx, submatrix, exact_input, charge!)
            else
                fast = closure_terminating_action(ctx, submatrix, exact_input, charge!)
                fast === nothing && (fast = closure_rotation_action(ctx, submatrix, exact_input, charge!))
                fast === nothing && (fast = closure_common_shift_action(ctx, submatrix, exact_input, charge!))
                fast === nothing && (fast = closure_recurrence_action(ctx, submatrix, exact_input, charge!))
                fast
            end
            action === nothing && return nothing
            result[block] = map(closure_narrow, action)
        end
    catch error
        error isa Union{ClosureStop,OverflowError} || rethrow()
        return nothing
    end
    return result
end
