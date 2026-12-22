using LinearAlgebra: tr
using Symbolics: @variables
using SymbolicQuantumTheory: BoundQuantumSum

@testset "Local trace declarations" begin
    @variables α
    @algebra TraceSpin HilbertSpace(:trace_spin; dimension=2) begin
        @hermitian X Z
        @operator A B C
        @adjoints A => B
        @derived difference = X - Z
        @trace X = 0
        @trace Z = 0
        @trace X * Z = 0
        @trace X * Z * C = 1
        @trace difference = 0
        @trace A = α + im
        @products begin
            X * X => 1
            Z * Z => 1
        end
    end
    a, b = TraceSpin(:trace_a), TraceSpin(:trace_b; α=3)
    @test isempty(a.families)
    @test length(a.traces) == 6
    @test tr(a.X; max_terms=0) == 0
    @test tr(a.Z; max_terms=0) == 0
    @test simplify(tr(a.X * a.X); max_terms=0) == 2
    @test simplify(tr(a.Z * a.X); max_terms=0) == 0
    @test simplify(tr(a.C * a.X * a.Z); max_terms=0) == 1
    @test simplify(tr(a.C * a.Z * a.X); max_terms=0) isa BoundQuantumSum
    @test tr(a.difference; max_terms=0) == 0
    @test isequal(tr(a.A; max_terms=0), α + im)
    @test isequal(simplify(tr(a.A'); max_terms=0), α - im)
    @test tr(b.A; max_terms=0) == 3 + im
    @test simplify(tr(b.B); max_terms=0) == 3 - im
    @test tr(b(α=5).A; max_terms=0) == 5 + im
    @test isequal(simplify(tr(a.A * b.A); max_terms=0), (α + im) * (3 + im))
    @test isequal(simplify(tr(α * b.A); max_terms=0), α * (3 + im))
    @test simplify(tr(a.X * a.C); max_terms=0) isa BoundQuantumSum
    @test simplify(a.X * a.Z) == a.X * a.Z
    @test simplify(generate_map(a.X * a.Z), a.core) == generate_map(a.X * a.Z)
    ψ = ket(:trace_rule_ket, a.space)
    @test simplify(a.X * ψ) == a.X * ψ

    H = a.space
    X, Z = operator(:X, H), operator(:Z, H)
    manual = QAlgebra(H; traces=(X => 3,), operators=(; X))
    @test tr(manual.X; max_terms=0) == 3
    manual_adjoint = QAlgebra(H; traces=(X' => 3im,), adjoints=(X => Z,), operators=(; X, Z))
    @test tr(manual_adjoint.Z; max_terms=0) == 3im
    @test_throws ArgumentError QAlgebra(H; traces=(X => 1, X => 2))
    @test_throws ArgumentError QAlgebra(H; traces=(X * Z => 1, Z * X => 2))
    @test_throws ArgumentError QAlgebra(H; traces=(X => Inf,))
    @test_throws ArgumentError QAlgebra(H; traces=(X => Z,))
    @test_throws ArgumentError QAlgebra(H; traces=(observable(:T, H) => im,))
    @test_throws ArgumentError QAlgebra(H; traces=(a.X => 1,))
    @test_throws ArgumentError QAlgebra(H; traces=(operator(identitymap(H)) => 1,))
    @test_throws ArgumentError QAlgebra(H; products=(X * X => 1,), traces=(X * X => 1,))
    @test_throws DimensionMismatch QAlgebra(b.space; traces=(X => 0,))
    @test_throws DimensionMismatch QAlgebra(H; traces=(ψ => 0,))
    @test_throws DimensionMismatch QAlgebra(H; traces=(ψ' => 0,))
    D = dense_domain(H, VectorSpace(:trace_rule_domain, ComplexField()))
    @test_throws DimensionMismatch QAlgebra(H; traces=(operator(Map(:R, Hom(D, H))) => 0,))
    unbounded_space = HilbertSpace(:trace_rule_infinite; properties=(Property(:infinite_dimensional),))
    @test_throws ArgumentError QAlgebra(unbounded_space; traces=(operator(identitymap(unbounded_space)) => 2,))
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@algebra BadTrace begin
        @operator R
        @trace R => 0
    end))

    @algebra TraceWithBases H begin
        @operator M
        @trace M = α
        @basis z(n ∈ 0:1) begin end
        @basis x(n ∈ 0:1) begin end
    end
    attached = with_overlaps(TraceWithBases, :z, :x, [1 0; 0 1])
    @test isequal(tr(attached.M; max_terms=0), α)
    rebound = attached(:trace_overlaps_rebound; α=7)
    @test tr(rebound.M; max_terms=0) == 7
    @test simplify(rebound.x(0)' * rebound.z(0)) == 1

    @algebra TraceWithoutDimension begin
        @operator R T
        @trace R = 0
        @trace R * T = 1
    end
    (; R, T) = TraceWithoutDimension
    @test tr(R; max_terms=0) == 0
    @test tr(R * T; max_terms=0) == 1
    unresolved = tr(T * R; max_terms=0)
    @test unresolved isa BoundQuantumSum
    @test Assumption(T * R, Property(:trace_exists)) in domain_conditions(unresolved)
    @test occursin("sum", repr(unresolved))
    substituted = substitute(tr(α * T * R), Dict(α => 2))
    @test Assumption(2 * T * R, Property(:trace_exists)) in domain_conditions(substituted)

    @algebra TraceWithoutEnumeration H begin
        @operator M K
        @trace M = 4
        @basis f(n ∈ 0:1) begin
            @eigen M => error("trace declaration should avoid invoking the basis action")
        end
    end
    @test tr(TraceWithoutEnumeration.M) == 4
    @test tr(TraceWithoutEnumeration.M * TraceWithoutEnumeration.K) isa BoundQuantumSum
end

@testset "Basis-independent traces and scoped support" begin
    H = HilbertSpace(:trace_qubit; dimension=2)
    @algebra TraceQubit H begin
        @operator A
        @basis z(n ∈ 0:1) begin
            @eigen A => n + 2
        end
        @basis x(n ∈ 0:1) begin
            @action A => (5 * x(n) - x(1 - n)) / 2
        end
        @overlaps z x sqrt(1 // 2) * [1 1; 1 -1]
    end
    @algebra ReverseTraceQubit TraceQubit.space begin
        @operator A
        @basis x(n ∈ 0:1) begin
            @action A => (5 * x(n) - x(1 - n)) / 2
        end
        @basis z(n ∈ 0:1) begin
            @eigen A => n + 2
        end
    end
    @algebra FallbackTraceQubit HilbertSpace(:trace_fallback; dimension=2) begin
        @operator A
        @basis x(n ∈ 0:1) begin end
        @basis z(n ∈ 0:1) begin
            @eigen A => n + 2
        end
    end
    (; A, z, x) = TraceQubit
    @test tr(A) isa BoundQuantumSum
    @test occursin("sum", repr(tr(A)))
    @test simplify(tr(A)) isa BoundQuantumSum
    @test simplify(expand(tr(A))) == simplify(expand(tr(ReverseTraceQubit.A))) ==
          simplify(expand(tr(FallbackTraceQubit.A))) == 5
    @test tr(operator_matrix(A, x)) == tr(operator_matrix(A, z)) == 5
    @test tr(operator_matrix(A, x; labels=[1])) == 5 // 2
    @test tr(operator_matrix(A, z; labels=[1])) == 3
    @test simplify(tr(A); max_terms=1) isa BoundQuantumSum
    @test_throws ArgumentError expand(tr(A); max_terms=1)
    @test_throws ArgumentError tr(A; max_terms=-1)
    @test !applicable(tr, A, z)
    @test_throws MethodError tr(A; labels=[0])
    @test_throws DimensionMismatch tr(z(0))
    @test_throws DimensionMismatch tr(z(0)')
    D = dense_domain(H, VectorSpace(:trace_domain, ComplexField()))
    R = operator(Map(:R, Hom(D, H)))
    @test_throws ArgumentError tr(R)

    u, v = z(0) + im * z(1), z(1)
    @test simplify(tr(u * v'); max_terms=0) == simplify(v' * u) == im
    ψ, ϕ = ket(:arbitrary_trace_ket, H), ket(:other_trace_ket, H)
    @test isequal(simplify(tr(ψ * ϕ')), simplify(ϕ' * ψ))
    forward, reverse = z(0) * z(1)', z(1) * z(0)'
    @test simplify(tr(forward * reverse)) == simplify(tr(reverse * forward)) == 1
    @test simplify(tr(operator(identitymap(H))); max_terms=0) == 2

    other = TraceQubit(:trace_spectator)
    @test simplify(expand(tr(A * other.A))) == 25
    @test simplify(expand(tr(A + other.A))) == 20
    spectator = SymbolicQuantumTheory.bind_algebra(operator(identitymap(other.space)), other)
    @test simplify(expand(tr(A * spectator))) == 10

    unknown = operator(:trace_unknown, H)
    formal = tr(unknown)
    @test formal isa BoundQuantumSum
    @test isequal(formal, tr(unknown))
    @test hash(formal) == hash(tr(unknown))
    @test occursin("sum", repr(formal))
    @test isempty(domain_conditions(formal))
    @test isempty(free_indices(formal))
    @test expand(formal) === formal
    renamed = rename_index(formal, only(formal.names) => :label)
    @test isempty(free_indices(renamed))
    @test occursin("label", repr(MIME"text/latex"(), renamed))
    @test expand(renamed) === renamed
    latex = repr(MIME"text/latex"(), formal)
    @test occursin(raw"\sum", latex)
    @test occursin(raw"\langle", latex) && occursin(raw"\rangle", latex)
    @test occursin("trace", latex) && occursin("unknown", latex)
    @test startswith(latex, raw"$$") && endswith(latex, raw"$$")
    @test belongs(formal + formal, ComplexField())
    @test belongs(im * formal, ComplexField())
    @test domain(formal * A) == domain(A)
    evidence = extend(Relations(), Equation(formal, 7))
    @test simplify(formal; relations=evidence) == 7
    @test simplify(renamed; relations=evidence) == 7
    @test simplify(2 * formal; relations=evidence) == 14
    @test isequal(tr(unknown), formal)
    replacement = extend(Relations(), Equation(unknown, A))
    rewritten, _ = substitute(formal, unknown, A, replacement)
    @test rewritten == tr(A)
    @test simplify(expand(rewritten)) == 5
    @variables scale
    rescaled = substitute(tr(scale * A), Dict(scale => 2))
    @test belongs(rescaled, ComplexField())
    @test simplify(expand(rescaled)) == 10

    @algebra InfiniteTrace begin
        @operator N
        @unitary S
        @basis level(n ∈ ℤ) begin
            @eigen N => n
            @action S => level(n + 1)
        end
    end
    (; N, S, level) = InfiniteTrace
    @test tr(operator_matrix(N, level; labels=[1, 2])) == 3
    @test tr(operator_matrix(S' * S, level; labels=[1, 2])) == 2
    @test tr(operator_matrix(S', level; labels=[1, 2]) * operator_matrix(S, level; labels=[1, 2])) == 1
    P = resolution(level; labels=[1, 2])
    @test simplify(tr(expand(P * N * P))) == 3
    @test simplify(tr(expand(P * S' * S * P))) == 2
    finite_rank = 2im * S * level(7) * level(9)' * S
    @test simplify(tr(finite_rank); max_terms=0) == 2im
    @test simplify(tr(S * level(7) * level(10)' * S); max_terms=0) == 0
    unverified = S * level(7) * level(8)' * N
    @test !isempty(domain_conditions(simplify(tr(unverified); max_terms=0)))
    @test_throws ArgumentError simplify(tr(S' * S))
    @test simplify(tr(S' * S - S' * S)) == 0

    @algebra DependentTrace HilbertSpace(:dependent_trace) begin
        @operator J
        @basis jm(j ∈ 0:1, m ∈ -j:j) begin
            @eigen J => j + 2m
        end
    end
    @test simplify(expand(tr(DependentTrace.J); max_terms=4)) == 3
    @test_throws ArgumentError expand(tr(DependentTrace.J); max_terms=3)
end

@testset "Finite spectral trace sums count algebraic multiplicity" begin
    @algebra IncompleteSpectrum HilbertSpace(:incomplete_spectrum; dimension=2) begin
        @operator A
        @eigenfamily known(n ∈ 0:0) begin
            @orthonormal
            @eigen A => 6
        end
    end
    (; A, known) = IncompleteSpectrum
    @test simplify(A * known(0)) == 6 * known(0)
    spectrum = Spec(A)
    @test spectrum.operator === A
    @test tr(A) isa BoundQuantumSum
    @test occursin("Spec", repr(spectrum))
    @test occursin("sum", repr(tr(A)))
    identity = operator(identitymap(IncompleteSpectrum.space))
    @test simplify(tr(identity)) == 2

    @algebra JordanTrace HilbertSpace(:jordan_trace; dimension=2) begin
        @operator J
        @basis z(n ∈ 0:1) begin
            @action J => n == 0 ? 3 * z(0) : 3 * z(1) + z(0)
        end
    end
    @test operator_matrix(JordanTrace.J, JordanTrace.z) == [3 1; 0 3]
    @test simplify(expand(tr(JordanTrace.J))) == 6
end

@testset "Density operators need positivity and trace one" begin
    @algebra DensityQubit HilbertSpace(:density_qubit; dimension=2) begin
        @operator Unknown Indefinite
        @trace Unknown = 1
        @trace Indefinite = 1
        @basis z(n ∈ 0:1) begin
            @eigen Indefinite => 3n - 1
        end
    end
    (; z) = DensityQubit
    P, Q = z(0) * z(0)', z(1) * z(1)'
    @test density(z(0)) == P
    @test satisfies(density(z(0)), OrthogonalProjection())
    @test_throws ArgumentError density(2 * z(0))
    ψ = ket(:unverified_density_state, DensityQubit.space)
    normalization = extend(Relations(), Assumption(ψ, Normalized()))
    @test_throws ArgumentError density(ψ)
    pure = density(ψ; relations=normalization)
    @test pure == ψ * ψ'
    @test simplify(tr(pure); relations=normalization) == 1
    @test density(pure; relations=normalization) === pure

    mixed = (1 // 3) * P + (2 // 3) * Q
    @test density(mixed; max_terms=0) === mixed
    @test isempty(density_conditions(mixed))
    @test !applicable(density, mixed, z)
    @test !applicable(density_conditions, mixed, z)
    @test satisfies(P + Q, Positive())
    @test simplify(tr(P + Q)) == 2
    @test_throws ArgumentError density(P + Q)
    @test simplify(tr(2 * P - Q)) == 1
    @test_throws ArgumentError density(2 * P - Q)

    @variables p q
    weighted = p * P + (1 - p) * Q
    p_positive = Assumption(p, Nonnegative())
    complement_positive = Assumption(1 - p, Nonnegative())
    pending = density_conditions(weighted)
    @test p_positive in pending
    @test complement_positive in pending
    @test_throws ArgumentError density(weighted)
    evidence = extend(Relations(), p_positive, complement_positive)
    @test isempty(density_conditions(weighted; relations=evidence))
    @test density(weighted; relations=evidence) === weighted
    @test density_conditions(weighted) == pending

    open_trace = p * P + q * Q
    pending_trace = density_conditions(open_trace)
    trace_condition = only(filter(condition -> condition isa Equation, pending_trace))
    @test trace_condition.right == 1
    @test density(open_trace; relations=extend(Relations(), pending_trace...)) === open_trace

    other = DensityQubit(:density_other)
    joint = z(0) * other.z(1)
    @test simplify(tr(density(joint))) == 1
    @test density(density(joint)) == joint * joint'

    @algebra InfiniteDensity begin
        @basis level(n ∈ ℤ) begin end
    end
    infinite_pure = density(InfiniteDensity.level(0))
    @test isempty(domain_conditions(tr(infinite_pure)))
    @test simplify(tr(infinite_pure); max_terms=0) == 1
    @test density(infinite_pure; max_terms=0) === infinite_pure

    unknown = operator(:unknown_density, DensityQubit.space)
    unknown_conditions = density_conditions(unknown)
    @test Assumption(unknown, Positive()) in unknown_conditions
    @test Equation(tr(unknown), 1) in unknown_conditions
    @test density_conditions(DensityQubit.Unknown) == (Assumption(DensityQubit.Unknown, Positive()),)
    @test_throws ArgumentError density(DensityQubit.Indefinite)

    unverified = operator(:unknown_infinite_density, InfiniteDensity.space)
    conditions = density_conditions(unverified)
    @test Set(conditions) == Set((Assumption(unverified, Positive()),
                                 Assumption(unverified, Property(:trace_exists)),
                                 Equation(tr(unverified), 1)))
    @test density(unverified; relations=extend(Relations(), conditions...)) === unverified
end
