const VanVleckModes = Dict{Int,Dict{Int,Number}}

# Store each operator once and group its coefficients by signed Fourier mode.
function van_vleck_rate(modes, relations, remaining)
    drive, operators = floquet_rate(modes, 1, 0, relations, remaining)
    rate = VanVleckModes()
    for (position, polynomial) in drive
        rate[position] = Dict{Int,Number}(mode => weight for ((_, mode), weight) in polynomial)
    end
    return rate, operators
end

function van_vleck_bracket(left, right, bracket_index, remaining)
    result = VanVleckModes()
    for (a, f) in left, (b, g) in right
        position = bracket_index(a, b)
        iszero(position) && continue
        modes = get!(Dict{Int,Number}, result, position)
        sign = a < b ? 1 : -1
        for (k, value) in f, (l, weight) in g
            charge_time_series!(remaining, 1)
            coefficient = reduce_exact_scalar(sign * value * weight)
            add_floquet_coefficient!(modes, Base.checked_add(k, l), coefficient)
        end
    end
    filter!(entry -> !isempty(last(entry)), result)
    return result
end

function add_van_vleck_modes!(result, source, scale, remaining)
    for (position, modes) in source
        combined = get!(Dict{Int,Number}, result, position)
        for (mode, value) in modes
            charge_time_series!(remaining, 1)
            add_floquet_coefficient!(combined, mode, scale * value)
        end
    end
    filter!(entry -> !isempty(last(entry)), result)
    return result
end

# D is the connection contribution before any adjoint actions. In the
# convention e^(-ikθ) its k-th coefficient is k times the coefficient of S=iK.
function van_vleck_cancel(rate, remaining)
    S = VanVleckModes()
    D = VanVleckModes()
    for (position, modes) in rate, (mode, value) in modes
        iszero(mode) && continue
        charge_time_series!(remaining, 1)
        derivative = -value
        get!(Dict{Int,Number}, D, position)[mode] = derivative
        inverse = basis_literal(1 // big(mode))
        get!(Dict{Int,Number}, S, position)[mode] = inverse * derivative
    end
    return S, D
end

function van_vleck_residuals(drive, bracket_index, order, remaining)
    bracket(a, b) = van_vleck_bracket(a, b, bracket_index, remaining)
    residuals = VanVleckModes[drive]
    S1, D1 = van_vleck_cancel(drive, remaining)
    generators = VanVleckModes[S1]
    order == 0 && return residuals, generators

    SH = bracket(S1, drive)
    SD = bracket(S1, D1)
    R1 = add_van_vleck_modes!(VanVleckModes(), SH, 1, remaining)
    add_van_vleck_modes!(R1, SD, 1 // 2, remaining)
    push!(residuals, R1)
    S2, D2 = van_vleck_cancel(R1, remaining)
    push!(generators, S2)
    order == 1 && return residuals, generators

    # exp(ad_S) H contributes [S₂,H] + [S₁,[S₁,H]]/2.
    # The connection contributes ([S₂,D₁]+[S₁,D₂])/2 + [S₁,[S₁,D₁]]/6.
    R2 = bracket(S2, drive)
    add_van_vleck_modes!(R2, bracket(S2, D1), 1 // 2, remaining)
    add_van_vleck_modes!(R2, bracket(S1, D2), 1 // 2, remaining)
    add_van_vleck_modes!(SH, SD, 1 // 3, remaining)
    add_van_vleck_modes!(R2, bracket(S1, SH), 1 // 2, remaining)
    push!(residuals, R2)
    S3, _ = van_vleck_cancel(R2, remaining)
    push!(generators, S3)
    return residuals, generators
end

function van_vleck_supported(terms, H)
    isempty(terms) && return selected_zero(H)
    result = ordered_sum(terms, H.algebra)
    return same_joint_endpoints(result, H) ? result : ordered_sum((result, selected_zero(H)), H.algebra)
end

function van_vleck_series(modes, H, period, hbar, order, relations, max_terms)
    if all(iszero, keys(modes))
        static = get(modes, 0, nothing)
        hamiltonian = static === nothing ? selected_zero(H) : van_vleck_supported((static,), H)
        return (; hamiltonian, kick_modes=Dict{Int,CanonicalExpr}())
    end

    remaining = Ref(Int(max_terms))
    drive, operators = van_vleck_rate(modes, relations, remaining)
    brackets = magnus_bracket_lookup(operators, H.algebra, relations, remaining)
    residuals, generators = van_vleck_residuals(drive, brackets, order, remaining)
    inverse_hbar = floquet_reciprocal(hbar, relations)
    inverse_turn = 1 / (2 * Symbolics.Num(π))
    # Keep the physical powers of λ = T/(2πℏ) outside the amplitude polynomial.
    factors = [(period^degree, inverse_hbar^degree, inverse_turn^degree) for degree in 0:order+1]

    mean_terms = CanonicalExpr[]
    for (degree, rate) in enumerate(residuals), position in sort!(collect(keys(rate)))
        weight = get(rate[position], 0, nothing)
        weight === nothing && continue
        charge_time_series!(remaining, 1)
        push!(mean_terms, floquet_scaled_operator(operators[position], weight, factors[degree]...))
    end
    hamiltonian = van_vleck_supported(mean_terms, H)

    kick_terms = Dict{Int,Vector{CanonicalExpr}}()
    for (degree, generator) in enumerate(generators), position in sort!(collect(keys(generator)))
        for (mode, weight) in generator[position]
            charge_time_series!(remaining, 1)
            # K = -iS. Its zero mode is absent by construction.
            terms = get!(Vector{CanonicalExpr}, kick_terms, mode)
            push!(terms, floquet_scaled_operator(operators[position], -im * weight, factors[degree + 1]...))
        end
    end
    kick_modes = Dict(mode => van_vleck_supported(terms, H) for (mode, terms) in kick_terms)
    return (; hamiltonian, kick_modes)
end
