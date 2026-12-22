function closure_shift_action(ctx, shift, action)
    action === nothing && return nothing
    iszero(shift) && return action
    weight = closure_scalar_function(ctx, exp, closure_narrow(shift))
    return Number[closure_scalar(ctx, weight * value) for value in action]
end

function closure_split_functions(ctx, gap)
    forward = closure_scalar_function(ctx, exp, closure_narrow(gap))
    backward = closure_scalar_function(ctx, exp, closure_narrow(-gap))
    return ((forward + backward) * (1 // 2), (forward - backward) * (1 // 2))
end

function closure_split_pair(ctx, gap, coordinates)
    even, odd = closure_split_functions(ctx, gap)
    x, y = coordinates
    # J = [0 1; 1 0] satisfies J² = I for every value of the gap.
    return Number[closure_add(ctx, even * x, odd * y),
                  closure_add(ctx, odd * x, even * y)]
end

function closure_centered_matrix(ctx, matrix, shift, charge!)
    charge!(size(matrix, 1))
    centered = Matrix{Number}(matrix)
    for i in axes(centered, 1)
        centered[i, i] = closure_proof_value(closure_scalar(ctx, centered[i, i] - shift))
    end
    return centered
end

function closure_verified_gap(ctx, variance)
    # A written square supplies a signed root even when its base has no
    # known sign. Both divided exponential templates are invariant under
    # exchanging the roots.
    parts = scalar_power_parts(scalar_raw(variance))
    if parts !== nothing && isequal(last(parts), 2)
        candidate = Symbolics.wrap(first(parts))
        if closure_pivot_nonzero(ctx, candidate) &&
           iszero(closure_proof_value(closure_scalar(ctx, candidate^2 - variance)))
            return candidate
        end
    end
    return closure_action_sqrt(ctx, variance)
end

function closure_quadratic_action(ctx, coordinates, first, second, variance, candidates)
    # A verified D²a = variance*a makes (a, Da) an invariant span.
    all(iszero(closure_proof_value(closure_add(ctx, v, -variance * a)))
        for (a, v) in zip(coordinates, second)) || return nothing
    if iszero(variance)
        return Number[closure_add(ctx, a, u) for (a, u) in zip(coordinates, first)]
    end

    gap = nothing
    for candidate in candidates
        scale = closure_negative_scale(candidate) ? -candidate : candidate
        closure_pivot_nonzero(ctx, scale) || continue
        if iszero(closure_proof_value(closure_scalar(ctx, scale^2 - variance)))
            gap = scale
            break
        end
    end
    gap === nothing && (gap = closure_verified_gap(ctx, variance))
    rotation = gap === nothing
    rotation && (gap = closure_verified_gap(ctx, closure_scalar(ctx, -variance)))
    gap === nothing && return nothing
    ratios = map(value -> closure_action_divide(ctx, value, gap), first)
    any(isnothing, ratios) && return nothing
    even, odd = if rotation
        closure_scalar_function(ctx, cos, closure_narrow(gap)),
        closure_scalar_function(ctx, sin, closure_narrow(gap))
    else
        closure_split_functions(ctx, gap)
    end
    return Number[closure_add(ctx, even * a, odd * ratio)
                  for (a, ratio) in zip(coordinates, ratios)]
end

function closure_two_dimensional_action(ctx, matrix, coordinates, charge!)
    # Subtract half the trace. The centered quadratic identity is
    # checked on the input before any divided scalar function is used.
    shift = closure_proof_value(closure_scalar(ctx, (matrix[1, 1] + matrix[2, 2]) * (1 // 2)))
    centered = iszero(shift) ? matrix : closure_centered_matrix(ctx, matrix, shift, charge!)
    a, b, c = centered[1, 1], centered[1, 2], centered[2, 1]
    action = if iszero(a) && iszero(centered[2, 2]) && isequal(b, c)
        charge!(4)
        closure_split_pair(ctx, c, coordinates)
    elseif iszero(a) && iszero(centered[2, 2]) && isequal(b, -c)
        charge!(4)
        closure_rotation_pair(ctx, c, coordinates)
    else
        first = closure_action_multiply(ctx, centered, coordinates, charge!)
        second = closure_action_multiply(ctx, centered, first, charge!)
        variance = closure_proof_value(closure_scalar(ctx, a^2 + b * c))
        closure_quadratic_action(ctx, coordinates, first, second, variance, (a, b, c))
    end
    return closure_shift_action(ctx, shift, action)
end

function closure_cubic_action(ctx, matrix, coordinates, variance, charge!)
    # D³a = variance*Da gives a stationary component plus a quadratic
    # moving component. Both projections are made only with proved divisors.
    first = closure_action_multiply(ctx, matrix, coordinates, charge!)
    second = closure_action_multiply(ctx, matrix, first, charge!)
    third = closure_action_multiply(ctx, matrix, second, charge!)
    all(iszero(closure_proof_value(closure_add(ctx, w, -variance * u)))
        for (u, w) in zip(first, third)) || return nothing

    moving = map(value -> closure_action_divide(ctx, value, variance), second)
    any(isnothing, moving) && return nothing
    stationary = Number[closure_add(ctx, a, -b) for (a, b) in zip(coordinates, moving)]
    action = closure_quadratic_action(ctx, moving, first, second, variance, ())
    action === nothing && return nothing
    return Number[closure_add(ctx, a, b) for (a, b) in zip(stationary, action)]
end

function closure_common_shift_action(ctx, matrix, coordinates, charge!)
    shift = matrix[1, 1]
    iszero(shift) && return nothing
    all(isequal(matrix[i, i], shift) for i in axes(matrix, 1)) || return nothing
    centered = closure_centered_matrix(ctx, matrix, shift, charge!)
    action = closure_terminating_action(ctx, centered, coordinates, charge!)
    action === nothing && (action = closure_rotation_action(ctx, centered, coordinates, charge!))
    return closure_shift_action(ctx, shift, action)
end

function closure_recurrence_action(ctx, matrix, coordinates, charge!)
    basis = Vector{Number}[coordinates]
    current = coordinates
    for order in eachindex(coordinates)
        current = closure_action_multiply(ctx, matrix, current, charge!)
        weights = closure_dependence(ctx, basis, current, charge!)
        if weights !== nothing
            weights = map(closure_proof_value, weights)
            # In a monic degree-m recurrence the coefficient of
            # the next-to-highest power is m*shift for a repeated root.
            shift = closure_proof_value(closure_scalar(ctx, last(weights) * (1 // order)))
            centered = closure_centered_matrix(ctx, matrix, shift, charge!)
            if order == 2
                first = closure_action_multiply(ctx, centered, coordinates, charge!)
                second = closure_action_multiply(ctx, centered, first, charge!)
                variance = closure_proof_value(closure_scalar(ctx, weights[1] + shift^2))
                # Use the verified normalized template first so symbolic
                # angles can still be zero at evaluation.
                action = closure_rotation_action(ctx, centered, coordinates, charge!)
                if action === nothing
                    action = closure_quadratic_action(ctx, coordinates, first, second, variance, ())
                end
            else
                action = closure_terminating_action(ctx, centered, coordinates, charge!)
                if action === nothing && order == 3
                    variance = closure_proof_value(closure_scalar(ctx, weights[2] + 3 * shift^2))
                    action = closure_cubic_action(ctx, centered, coordinates, variance, charge!)
                end
            end
            return closure_shift_action(ctx, shift, action)
        end
        push!(basis, current)
    end
    return nothing
end

