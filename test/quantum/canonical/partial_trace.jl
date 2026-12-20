@testset "Canonical partial trace" begin
    @algebra ReductionQubit HilbertSpace(:reduction_qubit; dimension=2) begin
        @observable X Z
        @trace X = 0
        @trace Z = 0
        @products begin
            X * X => 1
            Z * Z => 1
        end
        @basis state(n ∈ 0:1) begin
            @action X => state(1 - n)
            @eigen Z => 1 - 2 * n
        end
    end
    a, b, c = ReductionQubit(:a), ReductionQubit(:b), ReductionQubit(:c)
    Iₐ, Iᵦ, I꜀ = map(q -> operator(identitymap(q.space)), (a, b, c))
    product = b.Z * a.Z * b.Z
    @test ptrace(product, b; max_terms=0) == ptrace(a.Z * b.Z * b.Z, b.space) == 2 * a.Z
    @test ptrace(a.Z + b.Z, b) == ptrace(a.Z * Iᵦ, b) == 2 * a.Z
    @test ptrace((a.Z + b.Z) * a.Z, b) == 2 * Iₐ
    @test ptrace((a.Z + b.Z) * (a.Z + b.Z), b) == 4 * Iₐ
    @test ptrace(product, ()) === product
    @test ptrace(product, (a, b)) == ptrace(product, (b, a)) == tr(product) == 0
    @test_throws ArgumentError ptrace(product, (b, b.space))
    @test_throws ArgumentError ptrace(product, c)
    @test_throws ArgumentError ptrace(a.Z, b)
    @test_throws ArgumentError ptrace(product, :b)
    @test_throws DimensionMismatch ptrace(a.state(0), ())
    @test_throws ArgumentError ptrace(product, b; max_terms=-1)

    zero_reduction = ptrace(a.Z * b.Z * c.Z, b)
    @test quantum_role(zero_reduction) === :operator
    @test domain(zero_reduction) == codomain(zero_reduction) == Set((a.space, c.space))
    @test operator_matrix(zero_reduction, (a.state, c.state)) == zeros(Int, 4, 4)
    @test ptrace(ptrace(product * I꜀, b), c) == ptrace(product * I꜀, (c, b)) == 4 * a.Z

    a₀, a₁ = a.state(0), a.state(1)
    b₀, b₁ = b.state(0), b.state(1)
    amplitude = (1 + im) // 2
    bell = amplitude * (a₀ * b₀ + a₁ * b₁)
    ρ = density(bell)
    for (retained, traced) in ((a, b), (b, a))
        reduction = ptrace(ρ, traced)
        @test domain(reduction) == codomain(reduction) == Set((retained.space,))
        @test operator_matrix(reduction, retained.state) == [1//2 0; 0 1//2]
        @test tr(reduction) == tr(ρ) == 1
        @test tr(retained.Z * reduction) == expectation(bell, retained.Z) == 0
        @test reduction.algebra === retained
    end
    matrix = operator_matrix(ρ, (a.state, b.state))
    explicit = [sum(matrix[2i + k, 2j + k] for k in 1:2) for i in 0:1, j in 0:1]
    @test operator_matrix(ptrace(ρ, b), a.state) == explicit

    superposition = amplitude * (a₀ * b₀ + im * a₁ * b₀)
    @test operator_matrix(ptrace(density(superposition), b), a.state) ==
          [1//2 -im/2; im/2 1//2]
    dyad = (a₀ * (b₀ + im * b₁)) * (a₁ * b₁)'
    @test operator_matrix(ptrace(dyad, b), a.state) == [0 im; 0 0]
    closed = (b₀' * b₀) * a.Z
    @test_throws ArgumentError ptrace(closed, b)
    @test ptrace(closed * I꜀, c) == 2 * a.Z
    @test tr(closed * I꜀) == 0
    @test ptrace((b₀' * b₀)' * a.Z * I꜀, c) == 2 * a.Z

    fallback = ptrace(ρ, b; max_terms=0)
    @test domain(fallback) == codomain(fallback) == Set((a.space,))
    @test quantum_role(fallback) === :operator
    @test occursin("ptrace", sprint(show, fallback))
    @test occursin(raw"\operatorname{Tr}", sprint(show, MIME"text/latex"(), fallback))
    @test fallback.algebra === a
    @test tr(fallback; max_terms=0) == tr(ρ; max_terms=0) == 1
    joint_fallback = ptrace(ρ * I꜀, b; max_terms=0)
    @test domain(joint_fallback) == codomain(joint_fallback) == Set((a.space, c.space))
    @test quantum_role(joint_fallback) === :operator
    @test operator_matrix(ptrace(joint_fallback, c), a.state) ==
          operator_matrix(ptrace(ρ * I꜀, (b, c)), a.state)

    H = HilbertSpace(:unknown_reduction_dimension)
    Iₕ = operator(identitymap(H))
    unknown_identity_trace = ptrace(a.Z * Iₕ, H)
    @test domain(unknown_identity_trace) == Set((a.space,))
    @test occursin("tr", sprint(show, unknown_identity_trace))
    @test !isempty(domain_conditions(unknown_identity_trace))
    finite_partial = ptrace(a.Z + Iₕ, H)
    @test domain(finite_partial) == Set((a.space,))
    @test !isempty(domain_conditions(finite_partial))
    K = HilbertSpace(:other_unknown_reduction_dimension)
    Iₖ = operator(identitymap(K))
    unknown_product = a.Z * Iₕ * Iₖ
    @test ptrace(ptrace(unknown_product, H), K) == ptrace(unknown_product, (H, K))

    infinite = HilbertSpace(:reduction_infinite; properties=(Property(:infinite_dimensional),))
    Iₗ = operator(identitymap(infinite))
    infinite_spectator = Iₐ * Iₗ
    @test_throws ArgumentError ptrace(infinite_spectator, infinite)
    cancellation = infinite_spectator - infinite_spectator
    @test tr(cancellation; max_terms=0) == 0
    @test operator_matrix(ptrace(cancellation, infinite; max_terms=0), a.state) == zeros(Int, 2, 2)
    @test operator_matrix(ptrace((a.Z - a.Z) * Iₗ, infinite), a.state) == zeros(Int, 2, 2)
end
