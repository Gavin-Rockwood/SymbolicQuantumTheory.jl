"""
    CommutatorClosureResult

A verified linear span under commutation with a fixed generator. Column `j`
of `matrix` expresses the commutator of the generator with `operators[j]`.
The input is reconstructed with `coordinates`. For an inconclusive search,
both arrays are `nothing` and `reason` identifies the stopping condition.
"""
struct CommutatorClosureResult{O,M,C}
    status::Symbol
    operators::O
    matrix::M
    coordinates::C
    reason::Union{Symbol,Nothing}
end

function Base.show(io::IO, result::CommutatorClosureResult)
    count = length(result.operators)
    print(io, "CommutatorClosureResult(", result.status, ", ", count,
          count == 1 ? " operator" : " operators")
    result.reason === nothing || print(io, ", ", result.reason)
    print(io, ')')
end

function Base.show(io::IO, ::MIME"text/plain", result::CommutatorClosureResult)
    show(io, result)
    if get(io, :compact, false) || result.status !== :closed || !(1 <= length(result.operators) <= 6)
        return
    end
    print(io, "\nOperators: ")
    show(IOContext(io, :compact => true), result.operators)
    print(io, "\nMatrix: ")
    show(io, result.matrix)
    print(io, "\nCoordinates: ")
    show(io, result.coordinates)
end

"""
    commutator_closure(S, A; relations=Relations(), max_steps=1000, max_terms=4096)

Find an ordered operator span containing `A` and closed under `[S, ⋅]`.
`max_steps` bounds the number of explored columns. `max_terms` limits
word and term work, including intermediate expansions. A closed result
certifies the commutators by reconstruction. It need not be a minimal span.
"""
function commutator_closure end

struct ClosureStop <: Exception
    reason::Symbol
end

closure_inconclusive(operators, reason) =
    CommutatorClosureResult(:inconclusive, Tuple(operators), nothing, nothing, reason)

closure_add(ctx, a, b) = a + b
closure_fallback(ctx, S, A, step!) = nothing

function check_closure_limits(max_steps, max_terms)
    max_steps >= 0 || throw(ArgumentError("max_steps must be nonnegative"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
end

function closure_search(ctx, S, A; max_steps=1000, max_terms=4096)
    check_closure_limits(max_steps, max_terms)
    operators = typeof(A)[]
    indices = Dict{Any,Int}()
    remaining = max_terms
    attempts = 0
    chain_attempted = false
    function step!()
        attempts < max_steps || throw(ClosureStop(:max_steps))
        attempts += 1
        return nothing
    end
    function charge_chain!(count)
        count <= remaining || throw(ClosureStop(:max_terms))
        remaining -= count
        closure_action_charge!(ctx, count)
    end
    function try_chain(max_depth=min(8, max_steps - attempts))
        chain_attempted && return nothing
        max_depth > 0 || return nothing
        chain_attempted = true
        return closure_chain_search(ctx, S, A, step!, charge_chain!; max_depth)
    end
    function column(expr)
        terms = closure_terms(ctx, expr)
        remaining -= length(terms)
        remaining >= 0 || throw(ClosureStop(:max_terms))
        weights = Dict{Int,Number}()
        for (weight, key) in terms
            iszero(weight) && continue
            index = get!(indices, key) do
                remaining -= 1
                remaining >= 0 || throw(ClosureStop(:max_terms))
                push!(operators, closure_operator(ctx, key))
                return length(operators)
            end
            weights[index] = haskey(weights, index) ? closure_add(ctx, weights[index], weight) : weight
        end
        coordinates = Number[get(weights, i, 0) for i in eachindex(operators)]
        reconstructed = closure_reconstruct(ctx, operators, coordinates)
        closure_equivalent(ctx, expr, reconstructed) || throw(ClosureStop(:unsupported_form))
        return weights
    end
    try
        coordinates = column(A)
        mapped = Dict{Int,Number}[]
        cursor = 1
        while cursor <= length(operators)
            if cursor >= 5 && length(operators) > cursor && length(operators) + 4 <= max_steps
                result = try
                    try_chain(min(4, max_steps - length(operators)))
                catch error
                    error isa ClosureStop && error.reason === :unsupported_form || rethrow()
                    nothing
                end
                result === nothing || return result
            end
            # The dense public matrix must fit the same storage bound as the search.
            length(operators) <= div(max_terms, length(operators)) || throw(ClosureStop(:max_terms))
            step!()
            image = closure_bracket(ctx, S, operators[cursor])
            push!(mapped, column(image))
            cursor += 1
        end
        n = length(operators)
        matrix = Number[get(mapped[j], i, 0) for i in 1:n, j in 1:n]
        vector = Number[get(coordinates, i, 0) for i in 1:n]
        return CommutatorClosureResult(:closed, Tuple(operators), matrix, vector, nothing)
    catch error
        error isa ClosureStop || rethrow()
        if error.reason === :unsupported_form && attempts < max_steps &&
           (attempts > 1 || length(operators) > 1)
            result = try
                if length(operators) > 1
                    rate = closure_fallback(ctx, S, A, step!)
                    if rate !== nothing
                        return CommutatorClosureResult(:closed, (A,), reshape(Number[rate], 1, 1), Number[1], nothing)
                    end
                end
                try_chain()
            catch fallback_error
                fallback_error isa ClosureStop || rethrow()
                return closure_inconclusive(operators, fallback_error.reason)
            end
            result === nothing || return result
        end
        return closure_inconclusive(operators, error.reason)
    end
end
