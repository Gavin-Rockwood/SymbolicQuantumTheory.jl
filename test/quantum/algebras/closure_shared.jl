# Included in the standalone shared-quantum module, without canonical mechanics.
include(joinpath(source_root, "quantum", "algorithms", "algorithms.jl"))

struct ClosureFixture end

closure_terms(::ClosureFixture, operator) =
    [(weight, key) for (key, weight) in enumerate(operator) if !iszero(weight)]

closure_operator(::ClosureFixture, key) = ntuple(i -> i == key ? 1 : 0, 2)
closure_reconstruct(::ClosureFixture, operators, coordinates) =
    ntuple(i -> sum((weight * op[i] for (op, weight) in zip(operators, coordinates)); init=0), 2)
closure_bracket(::ClosureFixture, rate, operator) = (-rate * operator[2], rate * operator[1])
closure_equivalent(::ClosureFixture, A, B) = A == B

@testset "Commutator closure without canonical mechanics" begin
    @test !isdefined(@__MODULE__, :CanonicalQuantumMechanics)
    context = ClosureFixture()
    result = closure_search(context, 2, (1, 0))
    @test result.status === :closed
    @test result.operators == ((1, 0), (0, 1))
    @test result.coordinates == [1, 0]
    @test result.matrix == [0 -2; 2 0]
    for (j, operator) in enumerate(result.operators)
        @test closure_reconstruct(context, result.operators, result.matrix[:, j]) ==
              closure_bracket(context, 2, operator)
    end
end

@testset "Exponential action without canonical mechanics" begin
    context = ClosureFixture()
    rotation = closure_search(context, 2, (1, 0))
    @test all(iszero(reduce_exact_scalar(a - b)) for (a, b) in zip(
        closure_exponential_action(context, rotation),
        [exact_scalar_call(cos, 2), exact_scalar_call(sin, 2)]))
    @test closure_exponential_action(context, rotation; max_terms=3) === nothing
    commuting = closure_search(context, 0, (1, 0))
    @test closure_exponential_action(context, commuting) == [1]
    empty = closure_search(context, 2, (0, 0))
    @test isempty(closure_exponential_action(context, empty))

    chain = CommutatorClosureResult(:closed, (:a, :b, :c, :d),
                                   [0 0 0 0; 3 0 0 0; 0 1 0 0; 0 0 0 2],
                                   [1, 0, 0, 1], nothing)
    @test isequal(closure_exponential_action(context, chain),
                  Number[1, 3, 3//2, exact_scalar_call(exp, 2)])

    integer_chain = CommutatorClosureResult(:closed, (:a, :b), [0 0; 3 0], [1, 0], nothing)
    integer_action = closure_exponential_action(context, integer_chain)
    @test isequal(integer_action, Number[1, 3])
    @test all(x -> x isa Union{Int,Rational{Int}}, integer_action)

    # A single connected component contains both a stationary component
    # and the rotation. The input includes both components.
    exchange = CommutatorClosureResult(:closed, (:nx, :ny, :t, :td),
                                      [0 0 1 1; 0 0 -1 -1; -1 1 0 0; -1 1 0 0],
                                      [1, 0, 0, 0], nothing)
    cosine, sine = exact_scalar_call(cos, 2), exact_scalar_call(sin, 2)
    actual = closure_exponential_action(context, exchange)
    expected = [(1 + cosine) / 2, (1 - cosine) / 2, -sine / 2, -sine / 2]
    @test all(iszero(reduce_exact_scalar(a - b)) for (a, b) in zip(actual, expected))

    unsupported = CommutatorClosureResult(:closed, (:a, :b, :c),
                                           [0 0 1; 1 0 0; 0 1 0], [1, 0, 0], nothing)
    @test closure_exponential_action(context, unsupported) === nothing
    tiny = CommutatorClosureResult(:closed, (:a, :b), [0.0 1e-300; 1e-300 0.0], [1, 0], nothing)
    @test closure_exponential_action(context, tiny) === nothing
end


@testset "Shifted and split actions without canonical mechanics" begin
    context = ClosureFixture()
    solved(matrix, input; kwargs...) = closure_exponential_action(context,
        CommutatorClosureResult(:closed, Tuple(axes(matrix, 1)), matrix, input, nothing);
        kwargs...)
    same_action(actual, expected) = actual !== nothing && length(actual) == length(expected) &&
        all(iszero(reduce_exact_scalar(a - b)) for (a, b) in zip(actual, expected))

    exp2 = exact_scalar_call(exp, 2)
    sine, cosine = exact_scalar_call(sin, 3), exact_scalar_call(cos, 3)
    @test same_action(solved([2 -3; 3 2], [1, 0]), [exp2 * cosine, exp2 * sine])
    @test same_action(solved([2 0; 3 2], [1, 0]), [exp2, 3exp2])
    @test same_action(solved([2 0 0; 3 2 0; 0 1 2], [1, 0, 0]),
                      [exp2, 3exp2, (3//2) * exp2])
    @test solved([2 0 0; 3 2 0; 0 1 2], [1, 0, 0]; max_terms=12) === nothing

    r = Symbolics.variable(:r)
    @test same_action(solved(Number[2 0 0; r 2 0; 0 r 2], [1, 0, 0]),
                      [exp2, r * exp2, (r^2 * (1//2)) * exp2])
    # Krylov vectors can acquire scalar types absent from the input.
    @test solved(Number[0 0 1; 1//2 0 0; 0 1 0], [1, 0, 0]) === nothing
    @test solved(Number[0 0 1; r 0 0; 0 1 0], [1, 0, 0]) === nothing
    exp_r, exp_neg_r = exact_scalar_call(exp, r), exact_scalar_call(exp, -r)
    even, odd = (exp_r + exp_neg_r) * (1//2), (exp_r - exp_neg_r) * (1//2)
    @test same_action(solved(Number[0 r; r 0], [1, 0]), [even, odd])
    @test same_action(solved(Number[2 r; r 2], [1, 0]), [exp2 * even, exp2 * odd])
    @test solved([0 0; 0 0], [1, 0]) == [1, 0]

    exp1, exp_neg1 = exact_scalar_call(exp, 1), exact_scalar_call(exp, -1)
    @test same_action(solved(Number[0 1//2; 2 0], [1, 0]),
                      [(exp1 + exp_neg1) * (1//2), exp1 - exp_neg1])
    @test solved(Number[r 0; 1 0], [1, 0]) === nothing

    # The repeated root of this companion matrix is invisible in its diagonal.
    @test same_action(solved([0 0 8; 1 0 -12; 0 1 6], [1, 0, 0]),
                      [exp2, -exp2, exp2 * (1//2)])

    # A cubic recurrence with a stationary component and two split roots.
    @test same_action(solved([0 0 0; 1 0 1; 0 1 0], [1, 0, 0]),
                      [1, (exp1 - exp_neg1) * (1//2), (exp1 + exp_neg1) * (1//2) - 1])

    for matrix in ([2 -3; 3 2], [2 0; 3 2], [2 0 0; 3 2 0; 0 1 2],
                   Number[0 1//2; 2 0], [0 0 0; 1 0 1; 0 1 0],
                   [0 0 8; 1 0 -12; 0 1 6])
        input = [i == 1 ? 1 : 0 for i in axes(matrix, 1)]
        answer = solved(matrix, input)
        @test Float64.(map(numerical, answer)) ≈ exp(Float64.(matrix)) * input
    end
end
