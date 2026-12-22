@testset "Canonical partial trace" begin
    @algebra ReductionQubit HilbertSpace(:reduction_qubit; dimension=2) begin
        @hermitian X Z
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
    whole = ptrace(product, (a, b))
    @test whole isa SymbolicQuantumTheory.BoundQuantumSum
    @test whole == ptrace(product, (b, a)) == tr(product)
    @test simplify(tr(product)) == 0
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
        @test simplify(tr(reduction)) == simplify(tr(ρ)) == 1
        @test simplify(tr(expand(retained.Z * reduction))) == expectation(bell, retained.Z) == 0
        @test reduction.algebra === retained
    end
    reduce_a, reduce_b = ptrace(ρ, b), ptrace(ρ, a.space)
    latex(expr) = repr(MIME"text/latex"(), expr)
    @test reduce_b.method === (+)
    @test startswith(latex(reduce_b), raw"$$\frac{1}{2}\,\left(")
    @test occursin(raw"\lvert{0}\rangle_{\mathrm{b}}\,\langle{0}\rvert_{\mathrm{b}}", latex(reduce_b))
    @test occursin(raw"\lvert{1}\rangle_{\mathrm{b}}\,\langle{1}\rvert_{\mathrm{b}}", latex(reduce_b))
    @test !occursin(raw"\mathrm{state}", latex(reduce_b))
    @test occursin("[state,a]", repr(reduce_a)) && occursin("[state,b]", repr(reduce_b))
    @test !occursin("[state,a]", repr(reduce_b))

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
    @test simplify(tr(closed * I꜀)) == 0
    @test ptrace((b₀' * b₀)' * a.Z * I꜀, c) == 2 * a.Z

    fallback = ptrace(ρ, b; max_terms=0)
    @test domain(fallback) == codomain(fallback) == Set((a.space,))
    @test quantum_role(fallback) === :operator
    @test occursin("ptrace", sprint(show, fallback))
    @test occursin(raw"\operatorname{Tr}", sprint(show, MIME"text/latex"(), fallback))
    @test fallback.algebra === a
    realized_fallback = generate_map(fallback)
    @test domain(realized_fallback) == codomain(realized_fallback) == a.space
    @test QExpr(realized_fallback) == fallback
    @test simplify(tr(fallback); max_terms=0) == simplify(tr(ρ); max_terms=0) == 1
    joint_fallback = ptrace(ρ * I꜀, b; max_terms=0)
    @test domain(joint_fallback) == codomain(joint_fallback) == Set((a.space, c.space))
    @test quantum_role(joint_fallback) === :operator
    @test operator_matrix(ptrace(joint_fallback, c), a.state) ==
          operator_matrix(ptrace(ρ * I꜀, (b, c)), a.state)

    H = HilbertSpace(:unknown_reduction_dimension)
    Iₕ = operator(identitymap(H))
    unknown_identity_trace = ptrace(a.Z * Iₕ, H)
    @test domain(unknown_identity_trace) == Set((a.space,))
    @test occursin("sum", sprint(show, unknown_identity_trace))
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
    @test_throws ArgumentError ptrace(a₀ * a₁' * Iₗ, infinite)
    cancellation = infinite_spectator - infinite_spectator
    @test simplify(tr(cancellation); max_terms=0) == 0
    @test operator_matrix(ptrace(cancellation, infinite; max_terms=0), a.state) == zeros(Int, 2, 2)
    @test operator_matrix(ptrace((a.Z - a.Z) * Iₗ, infinite), a.state) == zeros(Int, 2, 2)
end

@testset "A finite cutoff is not a full identity" begin
    @algebra CutoffTrace HilbertSpace(:trace_cutoff_display; dimension=3) begin
        @basis state(n ∈ 0:2) begin end
    end
    a = CutoffTrace(:a)
    P = resolution(a.state; labels=0:1)
    scaled = simplify(P / 2)
    @test scaled != operator(identitymap(a.space)) / 2
    @test operator_matrix(scaled, a.state) == [1//2 0 0; 0 1//2 0; 0 0 0]
end

@testset "Ordered local trace contraction and scoped fallback" begin
    @algebra ContractionQubit HilbertSpace(:contraction_qubit; dimension=2, pairing=:transition) begin
        @hermitian D
        @unitary X
        @operator M
        @basis state(n ∈ 0:1) begin
            @action X => state(1 - n)
            @eigen D => n + 2
        end
    end
    a, b = ContractionQubit(:contract_left), ContractionQubit(:contract_right)
    (; X, D, M, state) = b
    u, v = state(0), state(1)
    coefficient = 2 - 3im
    word = coefficient * X * u * v' * D
    held = tr(word)
    @test held isa SymbolicQuantumTheory.BoundQuantumSum
    @test simplify(held; max_terms=0) == tr(operator_matrix(word, state)) == 6 - 9im
    @test simplify(tr(word'); max_terms=0) == 6 + 9im
    ψ = u + im * v
    @test simplify(tr(X * D * ψ * ψ'); max_terms=0) == expectation(ψ, X * D) == im

    retained = a.state(0) * a.state(1)'
    reduced = ptrace(word * retained, b; max_terms=0)
    @test operator_matrix(reduced, a.state) == [0 6-9im; 0 0]
    @test ptrace(retained * word, b.space; max_terms=0) == reduced
    @test simplify(tr(reduced); max_terms=0) == 0

    relation = Equation(v' * M * u, QExpr(7 + 2im))
    scope = extend(Relations(), relation)
    open_dyad = M * u * v'
    @test simplify(tr(open_dyad); max_terms=0) isa Point
    @test simplify(tr(open_dyad); relations=scope, max_terms=0) == 7 + 2im
    @test operator_matrix(ptrace(retained * open_dyad, b; relations=scope, max_terms=0), a.state) ==
          [0 7+2im; 0 0]

    restricted = dense_domain(b.space, VectorSpace(:trace_contraction_domain, ComplexField()))
    R = operator(Map(:R, Hom(restricted, b.space)); pairing=:transition)
    invalid = R * u * v'
    @test_throws Union{ArgumentError,DimensionMismatch} tr(invalid)
    @test_throws ArgumentError ptrace(retained * invalid, b; max_terms=0)
end

@testset "Complex cross terms in successive reductions" begin
    @algebra CrossTermQubit HilbertSpace(:cross_term_qubit; dimension=2) begin
        @hermitian Y
        @basis state(n ∈ 0:1) begin
            @action Y => (im * (1 - 2n)) * state(1 - n)
        end
    end
    a, b, c = map(CrossTermQubit, (:cross_left, :cross_middle, :cross_right))
    a₀, a₁ = a.state(0), a.state(1)
    b₀, b₁ = b.state(0), b.state(1)
    c₀, c₁ = c.state(0), c.state(1)
    bell = density(((1 + im) // 2) * (a₀ * b₀ + a₁ * b₁))
    boundaries = SymbolicQuantumTheory.validate_quantum_trace(bell, Relations())
    contract = SymbolicQuantumTheory.contract_quantum_trace
    @test contract(bell, boundaries, (), Relations(), 4; distribute=true) == 1
    kept = filter(boundary -> boundary.space == a.space, boundaries)
    direct = contract(bell, boundaries, kept, Relations(), 4; distribute=true)
    @test direct isa QExpr
    @test direct == ptrace(bell, b)

    reduce_a, reduce_b = ptrace(bell, b), ptrace(bell, a.space)
    latex(expr) = repr(MIME"text/latex"(), expr)
    Iᵦ = operator(identitymap(b.space))
    @test reduce_b.method === (+)
    @test latex(simplify(reduce_a)) == raw"$$\frac{1}{2}\,\hat{\mathrm{I}}_{\mathrm{cross\_left}}$$"
    @test latex(simplify(reduce_b)) == raw"$$\frac{1}{2}\,\hat{\mathrm{I}}_{\mathrm{cross\_middle}}$$"
    @test simplify(reduce_b) == Iᵦ / 2
    P, Q = b₀ * b₀', b₁ * b₁'
    unequal = simplify((1 // 3) * P + (2 // 3) * Q)
    @test unequal.method === (+)
    @test operator_matrix(unequal, b.state) == [1//3 0; 0 2//3]
    cross_term = simplify(P + Q + b₀ * b₁')
    @test cross_term != Iᵦ
    @test operator_matrix(cross_term, b.state) == [1 1; 0 1]

    ψ = (a₀ * b₀ * c₀ + im * a₁ * b₀ * c₀ + a₀ * b₁ * c₁ + a₁ * b₁ * c₁) / 2
    ρ = density(ψ)
    amplitudes = [1, 0, 0, 1, im, 0, 0, 1] * (1 // 2)
    dense = amplitudes * amplitudes'
    expected = [sum(dense[4i + k, 4j + k] for k in 1:4) for i in 0:1, j in 0:1]
    reduced = ptrace(ρ, (b, c))
    successive = ptrace(ptrace(ρ, b), c)
    @test operator_matrix(reduced, a.state) == operator_matrix(successive, a.state) == expected
    @test simplify(tr(reduced)) == simplify(tr(ρ)) == 1
    @test simplify(tr(a.Y * ρ); max_terms=0) == expectation(ψ, a.Y) == 1 // 2
    @test simplify(tr(expand(a.Y * reduced))) == 1 // 2

    limited = ptrace(ρ, (b, c); max_terms=1)
    @test domain(limited) == codomain(limited) == Set((a.space,))
    @test occursin("ptrace", repr(limited))
    @test simplify(tr(limited); max_terms=0) == 1
end
