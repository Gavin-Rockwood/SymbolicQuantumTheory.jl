using LinearAlgebra: I
using Symbolics: @variables

@testset "Held propagators retain scope and require evidence to cancel" begin
    @variables t u a T h
    @algebra PropagationQubit HilbertSpace(:propagator_qubit; dimension=2) begin
        @hermitian X Z
        @operator H(t, a) :hermitian
        @operator Unknown(t)
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
            @eigen Z => 1 - 2n
        end
    end
    (; X, Z, H, Unknown, z, space) = PropagationQubit
    unit = operator(identitymap(space))

    static = propagator(Z, (1, 4); time=t, hbar=2)
    @test static isa QExpr
    @test quantum_role(static) === :operator
    @test simplify(static) == exp((-3 // 2) * im * Z)
    @test simplify(propagator(Z, (4, 1); time=t, hbar=2)) == exp((3 // 2) * im * Z)

    driven = propagator(X + t * Z, (0, T); time=t)
    @test simplify(driven) == driven
    @test expand(driven) == driven
    @test occursin("propagator(", repr(MIME"text/plain"(), driven))
    @test occursin(raw"\mathcal{T}", repr(MIME"text/latex"(), driven))
    @test domain(driven) == codomain(driven) == Set((space,))
    @test quantum_role(driven * z(0)) === :ket
    @test_throws ArgumentError generate_map(driven)
    @test free_indices(driven) == Set((T,))
    for U in (static, driven)
        @test simplify(U' * U) == unit
        @test simplify(U * U') == unit
        @test U'' == U
    end

    unknown = propagator(Unknown(t), (0, T); time=t)
    @test simplify(unknown' * unknown) != unit
    @test simplify(unknown * unknown') != unit
    opaque = Unknown(1)
    conditional = propagator(opaque, (0, T); time=t)
    facts = Relations(assumptions=(Assumption(opaque, SelfAdjoint()),))
    @test simplify(conditional' * conditional, facts) == unit

    labeled = propagator(H(t, a), (0, T); time=t, hbar=2)
    equivalent = propagator(H(u, a), (0, T); time=u, hbar=2)
    @test isequal(labeled, equivalent)
    @test hash(labeled) == hash(equivalent)
    @test isequal(rename_index(labeled, :t => :u), equivalent)
    collision = substitute(labeled, Dict(a => t, T => t))
    @test free_indices(collision) == Set((t,))
    @test collision == propagator(H(u, t), (0, t); time=u, hbar=2)

    guarded = propagator(H(t, a), (0, T); time=t, hbar=h)
    nonzero = Assumption(h, Nonzero())
    @test nonzero in domain_conditions(guarded)
    @test free_indices(guarded) == Set((a, T, h))
    @test simplify(guarded' * guarded) != unit
    hbar_relations = Relations(assumptions=(nonzero,))
    @test simplify(guarded' * guarded, hbar_relations) == unit
    @test substitute(guarded, Dict(h => 2)) == labeled
    @test_throws DomainError substitute(guarded, Dict(h => 0))
    guarded_zero = substitute(guarded, Dict(T => 0))
    @test simplify(guarded_zero) != unit
    @test nonzero in domain_conditions(simplify(guarded_zero))
    @test simplify(guarded_zero, hbar_relations) == unit

    other = PropagationQubit(:propagator_other_qubit)
    joint = propagator(X * other.Z + t * Z * other.X, (0, T); time=t)
    @test domain(joint) == codomain(joint) == Set((space, other.space))
    @test operator_matrix(simplify(joint' * joint), (z, other.z)) == Matrix{Int}(I, 4, 4)

    zero_time = substitute(driven, Dict(T => 0))
    @test simplify(zero_time) == unit
    @test quantum_role(simplify(zero_time)) === :operator
    @test_throws DomainError propagator(Z, (0, 1); time=t, hbar=0)
    for bad_hbar in (im, Inf, NaN)
        @test_throws ArgumentError propagator(Z, (0, 1); time=t, hbar=bad_hbar)
    end
    @test_throws ArgumentError propagator(Z, (0, im); time=t)
    @test_throws ArgumentError propagator(Z, (0, 1); time=2t)
    @test_throws DimensionMismatch propagator(z(0), (0, 1); time=t)
end

@testset "Dyson and Magnus corrections follow time order" begin
    @variables t u v T
    @algebra PropagationSeries HilbertSpace(:propagator_series_qubit; dimension=2) begin
        @hermitian X Z
        @operator H(t) :hermitian
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
            @eigen Z => 1 - 2n
        end
    end
    (; H, X, Z, z, space) = PropagationSeries
    unit = operator(identitymap(space))

    U = propagator(H(t), (0, T); time=t, hbar=2)
    A(time) = (-im * (1 // 2)) * H(time)
    first = integral(A(u), u, (0, T))
    second = integral(integral(A(u) * A(v), v, (0, u)), u, (0, T))
    bracket = integral(integral((1 // 2) * commutator(A(u), A(v)), v, (0, u)), u, (0, T))
    @test dyson(U; order=0) == magnus(U; order=0) == unit
    @test dyson(U; order=1) == unit + first
    @test dyson(U; order=2) == unit + first + second
    @test magnus(U; order=1) == exp(first)
    @test magnus(U; order=2) == exp(first + bracket)
    @test magnus(U; order=2, generator=true) == first + bracket
    @test simplify(magnus(U; order=0, generator=true)) == simplify(0 * X)
    @test simplify(dyson(U; order=2)) == unit + first + second
    @test simplify(magnus(U; order=2)) == exp(first + bracket)
    @test free_indices(dyson(U; order=2)) == free_indices(magnus(U; order=2)) == Set((T,))
    @test domain(dyson(U; order=2)) == codomain(magnus(U; order=2)) == Set((space,))
    @test occursin(raw"\int", repr(MIME"text/latex"(), magnus(U; order=2)))
    @test_throws ArgumentError dyson(U; order=-1)
    @test_throws ArgumentError magnus(U; order=-1)

    integrand = last(terms(magnus(U; order=4, generator=true)))
    upper = T
    ranks = Dict{typeof(t),Int}()
    for rank in 1:4
        @test integrand.method === integral
        binding = only(integrand.arguments)
        @test isequal(binding.domain, (0, upper))
        ranks[binding.index] = rank
        upper = binding.index
        integrand = binding.body
    end
    integrand = substitute(integrand, ranks)
    # In log(1 + D), each term from D^k splits the ordered word into k Dyson
    # blocks. Ranks increase within each block, so a descent requires a cut.
    function dyson_partition_weight(word, cuts)
        any(i -> word[i] > word[i + 1] && !isodd(cuts >> (i - 1)), 1:3) && return 0 // 1
        blocks = 1 + count_ones(cuts)
        return (isodd(blocks) ? 1 : -1) // blocks
    end
    words = filter(allunique, collect(Iterators.product(1:4, 1:4, 1:4, 1:4)))
    reference = sum(words) do word
        weight = sum(cuts -> dyson_partition_weight(word, cuts), 0:7)
        weight * reduce(*, map(A, word))
    end
    difference = collect_coefficients(expand(integrand - reference; max_terms=256))
    @test simplify(difference) == simplify(0 * X)
    @test_throws r"exceeds max_terms" magnus(U; order=33, max_terms=32)
    @test_throws r"exceeds max_terms" dyson(U; order=33, max_terms=32)

    constant = propagator(Z, (0, T); time=t, hbar=2)
    generator = (-im * (1 // 2)) * Z
    quadratic = unit + T * generator + (T^2 / 2) * (generator * generator)
    @test simplify(dyson(constant; order=2)) == simplify(quadratic)
    @test simplify(magnus(constant; order=2)) == simplify(constant)
    @test simplify(dyson(constant; order=3)) ==
          simplify(quadratic + (T^3 / 6) * (generator * generator * generator))
    @test dyson(substitute(U, Dict(T => 0)); order=2) == unit
    @test magnus(substitute(U, Dict(T => 0)); order=2) == unit

    first_pulse = propagator(X, (0, 1 // 4); time=t)
    second_pulse = propagator(Z, (1 // 4, 3 // 4); time=t)
    sequence = second_pulse * first_pulse
    reversed = propagator(X, (1 // 2, 3 // 4); time=t) * propagator(Z, (0, 1 // 2); time=t)
    B1, B2 = (-im * (1 // 4)) * [0 1; 1 0], (-im * (1 // 2)) * [1 0; 0 -1]
    magnus_coefficient(sequence, order) = magnus(sequence; order, generator=true) -
                                          magnus(sequence; order=order - 1, generator=true)
    commutator_correction = (B2 * B1 - B1 * B2) / 2
    @test operator_matrix(magnus_coefficient(sequence, 2), z) == commutator_correction
    @test operator_matrix(magnus_coefficient(reversed, 2), z) == -commutator_correction
    commutator_matrix = B2 * B1 - B1 * B2
    cubic_correction = ((B2 - B1) * commutator_matrix - commutator_matrix * (B2 - B1)) / 12
    @test operator_matrix(magnus_coefficient(sequence, 3), z) == cubic_correction
    @test_throws ArgumentError magnus(sequence; order=4)
    expected = [1 0; 0 1] + B1 + B2 + (B1^2 + B2^2) / 2 + B2 * B1
    @test operator_matrix(dyson(sequence; order=2), z) == expected
end
