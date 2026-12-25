using LinearAlgebra: dot
using Symbolics: @variables, Symbolics

@testset "Nondegenerate perturbation of a Hermitian two-level system" begin
    @algebra PerturbedPair begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @basis bit(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => bit(1 - n)
            @action Y => im * (1 - 2n) * bit(1 - n)
        end
    end
    q = PerturbedPair(:pair)
    @variables ε Δ
    V = (2 * q.Z + q.Y, q.X - q.Z)
    @testset "Eigen-equation and orthonormality by degree" begin
        # Independent dense reference for Z + ε(2Z + Y) + ε²(X - Z).
        matrices = ([1 0; 0 -1], [2 -im; im -2], [-1 1; 1 1])
        dressed = [perturbation(q.Z, V, q.bit(n); parameter=ε, order=3) for n in 0:1]
        upper = first(dressed)
        @test upper isa PerturbationResult
        @test upper.order == 3 && isequal(upper.parameter, ε)
        @test Tuple(upper.energy_coefficients) == (1, 2, -1//2, -1)
        @test iszero(simplify(upper.energy - (1 + 2ε - ε^2 / 2 - ε^3); expand=true))
        components(state) = [simplify(q.bit(i)' * state) for i in 0:1]
        vectors = [map(components, r.state_coefficients) for r in dressed]
        @test vectors[1][1] == [1, 0]
        @test vectors[1][2] == [0, im//2]
        @test vectors[1][3] == [-1//8, 1//2 - im]
        rebuilt = sum(ε^k * vectors[1][k+1] for k in 0:3)
        @test all(iszero, simplify.(components(upper.state) - rebuilt; expand=true))
        for i in 1:2, degree in 0:3
            ψ, E = vectors[i], dressed[i].energy_coefficients
            lhs = sum(matrices[k+1] * ψ[degree-k+1] for k in 0:min(degree, 2))
            rhs = sum(E[k+1] * ψ[degree-k+1] for k in 0:degree)
            @test lhs == rhs
            @test isreal(ψ[degree+1][i])
            for j in 1:2
                overlap = sum(dot(ψ[k+1], vectors[j][degree-k+1]) for k in 0:degree)
                @test overlap == (i == j && degree == 0)
            end
        end
    end

    @testset "Gap evidence and invalid inputs" begin
        initial = q.bit(0)
        blocked = perturbation(Δ * q.Z, q.X, initial; gaps=:require)
        @test blocked.block_order == 0 && blocked.discovery === :incomplete
        @test only(blocked.conditions).reason === :unknown_gap
        @test isequal(only(blocked.conditions).gap, 2Δ)
        @test isequal(only(blocked.conditions).required, Assumption(2Δ, Nonzero()))
        facts = extend(Relations(), Assumption(2Δ, Nonzero()))
        symbolic = perturbation(Δ * q.Z, q.X, initial; relations=facts)
        @test iszero(simplify(symbolic.energy_coefficients[3] - 1 / (2Δ)))
        @test_throws ArgumentError perturbation(q.X, q.Z, initial)
        @test_throws ArgumentError perturbation(q.Z, im * q.X, initial)
        @test_throws ArgumentError perturbation(q.Z, q.X, initial; order=-1)
        @test_throws ArgumentError perturbation(q.Z, q.X, initial; max_terms=0)
        @test_throws ArgumentError perturbation(q.Z, ε * q.X, initial; parameter=ε)
        @test_throws DimensionMismatch perturbation(q.Z, PerturbedPair(:other).X, initial)
        diagonal = perturbation(q.Z, q.Z, initial)
        for correction in diagonal.state_coefficients[2:end]
            @test quantum_role(correction) === :ket
            @test codomain(correction) == Set((q.space,))
            @test iszero(squared_norm(correction))
        end
    end
end

@testset "Virtual Fock states without a basis cutoff" begin
    @algebra PerturbedMode begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    a, b = PerturbedMode(:left), PerturbedMode(:right)
    ψ(i, j) = a.fock(i) * b.fock(j)
    duffing(m, ω, α) = ω * m.N + (α / 2) * (m.N^2 - m.N)
    H0 = duffing(a, 5, -1//4) + duffing(b, 3, -1//3)
    V = a.a' * b.a + a.a * b.a'
    result = perturbation(H0, V, ψ(1, 1))
    # |20⟩ and |02⟩ contribute with gaps -7/4 and 7/3, respectively.
    @test Tuple(result.energy_coefficients) == (8, 0, -2//7)
    first_order = result.state_coefficients[2]
    @test numerical(simplify(ψ(2, 0)' * first_order)) ≈ -4sqrt(2) / 7
    @test numerical(simplify(ψ(0, 2)' * first_order)) ≈ 3sqrt(2) / 7
    @test simplify(ψ(1, 1)' * result.state_coefficients[3]) == -25//49
    resonant = duffing(a, 5, -2//1) + duffing(b, 3, -1//3)
    pair = perturbation(resonant, V, ψ(1, 1))
    @test pair.bare_states == (ψ(1, 1), ψ(2, 0))
    @test length(pair.branches) == 2
    @test all(b -> b.state_order == 1 && b.energy_order == 2, pair.branches)

    force = a.a + a.a'
    high = perturbation(a.N, force, a.fock(120); max_terms=64)
    @test high.energy_coefficients[3] == -1
    @test simplify(a.fock(121)' * high.state_coefficients[2]) == -11
    @test_throws ArgumentError perturbation(a.N, force, a.fock(120); order=1, max_terms=1)
    # A degenerate state first reachable on the second application of V.
    two_step = a.N^2 - 2 * a.N
    @test perturbation(two_step, force, a.fock(0); order=1).order == 1
    doublet = perturbation(two_step, force, a.fock(0); order=2)
    @test doublet.bare_states == (a.fock(0), a.fock(2))
    @test doublet.hamiltonian_coefficients[3][1,1] == 1
    @test numerical(doublet.hamiltonian_coefficients[3][1,2]) ≈ sqrt(2)
    @test_throws ArgumentError perturbation(a.N, force, a.fock(0); closed=true)
end

@testset "Resonances reached through virtual transitions" begin
    @algebra PerturbedChain begin
        @hermitian H X
        @basis level(n ∈ 0:2) begin
            @eigen H => n * (2 - n)
            @action X => n == 1 ? level(0) + level(2) : level(1)
        end
    end
    q = PerturbedChain(:chain)
    a, b = q.level(0), q.level(2)
    one = perturbation(q.H, q.X, a)
    both = perturbation(q.H, q.X, (a, b))
    @test one.bare_states == both.bare_states == (a, b)
    @test one.hamiltonian_coefficients == both.hamiltonian_coefficients
    @test one.hamiltonian_coefficients[3] == -ones(Int, 2, 2)
    sw = schrieffer_wolff(q.H, q.X; basis=q.level, blocks=(1,2,1), parameter=1)
    retained = [1, 3]
    @test operator_matrix(sw.hamiltonian_coefficients[3], q.level)[retained,retained] ==
          one.hamiltonian_coefficients[3]
    # The projector onto the first endpoint mixes the two energy branches.
    # Its dressed matrix stays in the original ordered endpoint basis.
    projector = a * a'
    at_one = perturbation(q.H, q.X, (a,b); parameter=1)
    @test transform(projector, at_one) == [0 -1//2; -1//2 0]
    @test transform(projector, at_one) ==
          operator_matrix(transform(projector, sw), q.level)[retained,retained]
    @test Set(last(b.energy_coefficients) for b in one.branches) == Set((0,-2))
    @test all(b -> b.state_order == 0 && b.energy_order == 2 && b.next_order == 3, one.branches)
    @test_throws ArgumentError one.state
    @test_throws ArgumentError perturbation(q.H, q.X, (a, a))
    @test_throws ArgumentError perturbation(q.H, q.X, (a, b); closed=true)
    partial = perturbation(q.H, q.X, a; max_terms=3)
    @test partial.discovery === :incomplete && only(partial.conditions).reason === :max_terms
    @test partial.block_order == 1
end

@testset "Scoped laws and retained-basis observables" begin
    space = HilbertSpace(:doublet; dimension=2)
    H, X = operator(:H, space), operator(:X, space)
    u, v = ket(:u, space), ket(:v, space)
    facts = (; eigenvalues=(u => 5, v => 5), actions=(X*u => v, X*v => u),
               orthonormal=(u,v))
    @variables ε
    pair = perturbation(H, X, u; facts..., parameter=ε)
    @test pair.bare_states == (u, v)
    @test pair.hamiltonian_coefficients[2] == [0 1; 1 0]
    @test pair.discovery === :complete
    @test pair.dressed_columns == (u, v)
    @test transform(X, pair) == [0 1; 1 0]
    @test Set(b.energy_coefficients for b in pair.branches) == Set(((5,1,0), (5,-1,0)))
    repeated = perturbation(H, X, (u,v); facts..., actions=(X*u=>u, X*v=>v), closed=true)
    @test isempty(repeated.branches)
    @test only(repeated.unresolved).reason === :degenerate
    @test only(repeated.unresolved).energy_coefficients == (5,1,0)
    @test first(only(repeated.unresolved).columns) == (u,v)
    @test_throws ArgumentError repeated.energy
    @test_throws ArgumentError perturbation(H, X, (u,v); eigenvalues=facts.eigenvalues)
    @test_throws ArgumentError perturbation(H, X, (u,v); facts..., actions=(X*u=>v, X*v=>2u))
    @test_throws ArgumentError perturbation(H, X, u; facts..., eigenvalues=(u=>4, u=>5))
    @test_throws ArgumentError perturbation(H, X, u; facts..., actions=(X*u=>u, X*u=>v))
    @test simplify(X * u) == X * u
end

@testset "Free oscillator labels and safe vacuum specialization" begin
    @algebra FreeOscillator begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n-1)
            @action a' => sqrt(n+1) * fock(n+1)
        end
    end
    @variables n m ω g
    a = FreeOscillator(:a)
    H, V = ω * a.N, g * (a.a + a.a')
    facts = Relations(positive=(ω,))
    symbolic = perturbation(H, V, a.fock(n); relations=facts)
    @test iszero(simplify(symbolic.energy_coefficients[3] + g^2 / ω))
    @test_throws ArgumentError perturbation(H, V, (a.fock(n), a.fock(m)); relations=facts)
    for k in 0:2
        direct = perturbation(H, V, a.fock(k); relations=facts)
        for degree in 0:2
            specialized = substitute(symbolic.state_coefficients[degree+1], n => k)
            @test domain(specialized) == Set() && codomain(specialized) == Set((a.space,))
            for j in 0:k+2
                left = simplify(a.fock(j)' * specialized, facts)
                right = simplify(a.fock(j)' * direct.state_coefficients[degree+1], facts)
                @test iszero(simplify(left - right))
            end
        end
    end
    @test_throws ArgumentError substitute((sqrt(n)/n) * a.fock(n-1), n => 0)
    b = FreeOscillator(:b)
    vanished = substitute(sqrt(n) * a.fock(n-1) * b.fock(1), n => 0)
    @test codomain(vanished) == Set((a.space, b.space))
    @test iszero(squared_norm(vanished))
    # Distinct spectator labels establish orthogonality even if δ(n,m)
    # on the first system is unknown.
    seeds = (a.fock(n)*b.fock(0), a.fock(m)*b.fock(1))
    @test perturbation(b.N, b.N, seeds; order=0).bare_states == seeds
end

@testset "Dressed observables, normalization and Hermiticity" begin
    @algebra PerturbProbe begin
        @hermitian X Z
        @basis bit(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => bit(1-n)
        end
    end
    q = PerturbProbe(:probe)
    @variables λ
    seed = q.bit(0)
    r = perturbation(q.Z, q.X, seed; parameter=λ)
    @test iszero(simplify(only(transform(q.Z, r)) - (1 - λ^2 / 2)))
    @test iszero(simplify(only(transform(q.X, r)) - λ))
    @test isone(only(transform(q.Z^0, r)))
    @test perturbation(q.Z, q.X, seed; parameter=0).state == seed
    @test perturbation(q.Z, q.X, seed; parameter=0).energy_coefficients == r.energy_coefficients
    @test_throws ArgumentError perturbation(q.Z, q.X, seed; actions=(q.X * seed => seed,))
    @test_throws ArgumentError perturbation(q.Z, q.X, seed; eigenvalues=(seed => 0,))
    @algebra BadAction begin
        @hermitian X Z
        @basis bit(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => (1+n)*bit(1-n)
        end
    end
    @test_throws ArgumentError perturbation(BadAction.Z, BadAction.X, BadAction.bit(0))
end

@testset "An indexed eigenfamily supplies the bare states and energy" begin
    space = HilbertSpace(:indexed_doublet; dimension=2)
    H, X = observable(:H, space), observable(:X, space)
    u(i) = eigenket(:ψ, H, 5; index=i)
    r = perturbation(H, X, u(0); actions=(X*u(0) => u(1), X*u(1) => u(0)))
    @test r.bare_states == (u(0), u(1))
    @test length(r.branches) == 2
    @test Set(b.energy_coefficients for b in r.branches) == Set(((5, 1, 0), (5, -1, 0)))
    @test r.hamiltonian_coefficients[2] == [0 1; 1 0]
    @test transform(X, r) == [0 1; 1 0]

    incomplete = perturbation(H, X, u(0))
    @test incomplete.discovery === :incomplete && incomplete.block_order == 0
    issue = only(incomplete.conditions)
    @test issue.reason === :missing_action && issue.degree == 1
    @test issue.formal_action isa SymbolicQuantumTheory.BoundQuantumSum
    @test isempty(free_indices(issue.formal_action))
end

@testset "Assumed gaps and stopped solves" begin
    @algebra AssumedMode begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    @variables ω Ω g
    a, b = AssumedMode(:a), AssumedMode(:b)
    ψ = a.fock(1) * b.fock(0)
    H0 = ω * a.N + Ω * b.N
    V = g * (a.a' * b.a + a.a * b.a' + a.a + a.a')
    @test_throws ArgumentError perturbation(H0, V, ψ; gaps=:maybe)

    r = perturbation(H0, V, ψ; order=3)
    @test r.block_order == 3 && !isempty(r.assumptions) && r.unconfirmed_zeros isa Tuple
    @test all(x -> x.kind === :gap && isequal(x.required, Assumption(x.gap, Nonzero())), r.assumptions)
    @test all(x -> 1 <= x.degree <= 3 && x.seed == ψ, r.assumptions)
    gaps = [x.gap for x in r.assumptions]
    @test all(!iszero(simplify(gaps[i] - σ * gaps[j]; expand=true))
              for i in eachindex(gaps) for j in 1:i-1 for σ in (1, -1))
    @test occursin("assumptions=$(length(r.assumptions)), unconfirmed_zeros=", repr(r))

    facts = extend(Relations(), (x.required for x in r.assumptions)...)
    again = perturbation(H0, V, ψ; order=3, gaps=:require, relations=facts)
    @test again.block_order == 3 && isempty(again.assumptions) && isempty(again.conditions)
    @test all(iszero(simplify(x - y; expand=true))
              for (x, y) in zip(again.energy_coefficients, r.energy_coefficients))
    components(result) = [simplify(k' * c) for c in result.state_coefficients
                          for k in result.bare_states[1:1]]
    @test all(iszero(simplify(x - y; expand=true)) for (x, y) in zip(components(again), components(r)))

    stopped = perturbation(H0, V, ψ; order=3, gaps=:require)
    @test stopped.block_order == 0 && length(stopped.conditions) >= 2
    @test all(x -> isequal(x.required, Assumption(x.gap, Nonzero())), stopped.conditions)
    for field in (:state, :energy, :dressed_columns, :effective_hamiltonian)
        err = try getproperty(stopped, field) catch e; e end
        @test err isa ArgumentError
        @test startswith(err.msg, "`$field` is unavailable: the solve stopped at order 0 of the requested 3: ")
        @test occursin("is not known to be nonzero (and $(length(stopped.conditions) - 1) more). " *
                       "Inspect `conditions`, or use order=0 to accept the lower-order result", err.msg)
        @test !(field in propertynames(stopped))
    end
    err = try transform(a.N, stopped) catch e; e end
    @test err isa ArgumentError && startswith(err.msg, "`transform` is unavailable: the solve stopped")
    @test occursin("\nStopped at order 0 of 3: the gap ", repr(stopped))
    @test length(stopped.energy_coefficients) == 1 && stopped.bare_states == (ψ,)
    @test length(stopped.branches) == 1
    @test perturbation(H0, V, ψ; order=0, gaps=:require).energy |> isequal(ω)

    space = HilbertSpace(:stopping; dimension=2)
    H, X = observable(:H, space), observable(:X, space)
    u = eigenket(:ψ, H, 5; index=0)
    missing_action = perturbation(H, X, u)
    err = try missing_action.state catch e; e end
    @test err isa ArgumentError && occursin("the action of ", err.msg)
    @test occursin(" is not declared. Inspect", err.msg)
    @test occursin("\nStopped at order 0 of 2: the action of ", repr(missing_action))

    short = perturbation(a.N, a.a + a.a', a.fock(0); max_terms=2)
    err = try short.effective_hamiltonian catch e; e end
    @test err isa ArgumentError && occursin("the calculation reached max_terms=2", err.msg)
end

@testset "A gap that vanishes identically still joins the block" begin
    @variables w
    # Equal energies written so that only expansion shows it.
    space = HilbertSpace(:hidden3; dimension=2)
    K, Y = operator(:K, space), operator(:Y, space)
    s, t = ket(:s, space), ket(:t, space)
    r = perturbation(K, Y, s; eigenvalues=(s => (w + 1)^2, t => w^2 + 2w + 1),
                     actions=(Y * s => t, Y * t => s), orthonormal=(s, t))
    @test r.bare_states == (s, t)
    @test isempty(r.assumptions)
end

@testset "Floating-point coefficients are rejected" begin
    @algebra FloatProbe begin
        @hermitian X Z
        @basis bit(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => bit(1 - n)
        end
    end
    q = FloatProbe(:q)
    seed = q.bit(0)
    @variables y λ
    message(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end
    rejected(f, name) = occursin("floating-point value", message(f)) && occursin("in $name. ", message(f))
    @test rejected(() -> perturbation(0.5 * q.Z, q.X, seed), "H0")
    @test rejected(() -> perturbation(1.0 * q.Z, q.X, seed), "H0")
    @test rejected(() -> perturbation(q.Z, (0.5y) * q.X, seed), "V1")
    @test rejected(() -> perturbation(q.Z, (q.X, 0.5 * q.X), seed), "V2")
    @test rejected(() -> perturbation(q.Z, q.X, seed; eigenvalues=(seed => 1.0,)), "eigenvalues")
    space = HilbertSpace(:floats; dimension=2)
    H, Y = operator(:H, space), operator(:Y, space)
    u, v = ket(:u, space), ket(:v, space)
    @test rejected(() -> perturbation(H, Y, u; eigenvalues=(u => 0, v => 1), orthonormal=(u, v),
                                      actions=(Y * u => 0.5 * v, Y * v => 0.5 * u)), "actions")
    @algebra FloatLaw begin
        @hermitian X Z
        @basis bit(n ∈ 0:1) begin
            @eigen Z => 0.5 * n
            @action X => bit(1 - n)
        end
    end
    @test rejected(() -> perturbation(FloatLaw.Z, FloatLaw.X, FloatLaw.bit(0)), "actions")
    exact = perturbation(q.Z, q.X, seed; parameter=0.5)
    @test numerical(exact.energy) ≈ 1 + 0.25 / 2
    @test rejected(() -> transform(0.5 * q.Z, exact), "the observable")
end

@testset "Hermiticity is checked wherever a column has an entry" begin
    space = HilbertSpace(:lopsided; dimension=2)
    H, X = operator(:H, space), operator(:X, space)
    u, v = ket(:u, space), ket(:v, space)
    facts = (; eigenvalues=(u => 5, v => 5), orthonormal=(u, v))
    # Only the column of u has an entry, so it is the earlier or the later column by seed order.
    for seeds in ((u, v), (v, u))
        err = try
            perturbation(H, X, seeds; facts..., actions=(X*u => v, X*v => 0*v))
        catch e
            e
        end
        @test err isa ArgumentError && occursin("inconsistent Hermitian actions", err.msg)
    end
end

@testset "Declared orthogonality groups cover copied solves" begin
    @algebra GroupedMode begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    a = GroupedMode(:a)
    r = perturbation(a.N, a.a + a.a', a.fock(1); order=1)
    groups = r.replay.ctx.groups
    @test sum(length, values(groups)) == length(r.replay.ctx.known) == 3
    @test !haskey(groups, nothing)
    @test isequal(transform(a.a + a.a', r), transform(a.a + a.a', r))
    @test sum(length, values(groups)) == 3
end

@testset "Symbolic Duffing pair against a dense recurrence" begin
    @algebra DuffingMode begin
        @operator a
        @derived N = a' * a
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end
    @variables ω1 ω2 α1 α2 g
    a, b = DuffingMode(:a), DuffingMode(:b)
    duffing(m, ω, α) = ω * m.N + (α / 2) * (m.N^2 - m.N)
    H0 = duffing(a, ω1, α1) + duffing(b, ω2, α2)
    V = g * (a.a' * b.a + a.a * b.a' + a.a' * b.a' + a.a * b.a)
    r = perturbation(H0, V, a.fock(1) * b.fock(0); order=2)
    @test r.block_order == 2 && isempty(r.unconfirmed_zeros)
    gaps = [x.gap for x in r.assumptions]
    @test !isempty(gaps)
    @test all(!iszero(simplify(gaps[i] - σ * gaps[j]; expand=true))
              for i in eachindex(gaps) for j in 1:i-1 for σ in (1, -1))

    # Independent dense Rayleigh-Schrödinger recurrence at a nondegenerate rational point.
    point = Dict(ω1 => 7//1, ω2 => 3//1, α1 => -1//4, α2 => -1//3, g => 1//5)
    cutoff = 5
    lower = [j == i + 1 ? sqrt(j) : 0.0 for i in 0:cutoff, j in 0:cutoff]
    one_mode = [i == j ? 1.0 : 0.0 for i in 0:cutoff, j in 0:cutoff]
    A, B = kron(lower, one_mode), kron(one_mode, lower)
    dense_V = point[g] * (A' * B + A * B' + A' * B' + A * B)
    level(n, ω, α) = point[ω] * n + point[α] / 2 * (n^2 - n)
    labels = [(n, m) for n in 0:cutoff for m in 0:cutoff]
    bare = [level(n, ω1, α1) + level(m, ω2, α2) for (n, m) in labels]
    seed = findfirst(==((1, 0)), labels)
    ψ0 = [i == seed ? 1.0 : 0.0 for i in eachindex(labels)]
    resolve(v) = [i == seed ? 0.0 : v[i] / (bare[seed] - bare[i]) for i in eachindex(v)]
    ψ1 = resolve(dense_V * ψ0)
    E1 = dot(ψ0, dense_V * ψ0)
    E2 = dot(ψ0, dense_V * ψ1)
    ψ2 = resolve(dense_V * ψ1 - E1 * ψ1) - (dot(ψ1, ψ1) / 2) * ψ0

    at_point(x) = numerical(Symbolics.substitute(x, point))
    for (degree, expected) in enumerate((bare[seed], E1, E2))
        @test isapprox(at_point(r.energy_coefficients[degree]), expected; atol=1e-12)
    end
    found = [[at_point(simplify(a.fock(n)' * (b.fock(m)' * ket))) for (n, m) in labels]
             for ket in r.state_coefficients]
    for (got, expected) in zip(found, (ψ0, ψ1, ψ2))
        @test all(isapprox.(got, expected; atol=1e-12))
        @test isapprox(imag(got[seed]), 0; atol=1e-12)
    end
    for degree in 0:2
        overlap = sum(dot(found[k+1], found[degree-k+1]) for k in 0:degree)
        @test isapprox(overlap, degree == 0; atol=1e-12)
    end
end

@testset "Perturbation amplitudes by ket and degree" begin
    @algebra AmplitudePair begin
        @operator H :hermitian
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @basis bit(n ∈ 0:1) begin
            @eigen H => 5
            @eigen Z => 1 - 2n
            @action X => bit(1 - n)
            @action Y => im * (1 - 2n) * bit(1 - n)
        end
    end
    q = AmplitudePair(:amplitude)
    lower, upper = q.bit(0), q.bit(1)
    @variables Δ

    result = perturbation(q.Z, (2 * q.Z + q.Y, q.X - q.Z), lower; order=2)
    table = coefficients(result)
    @test collect(keys(table)) == [lower, upper]
    @test table[lower] == (1, 0, -1//8)
    @test table[upper] == (0, im//2, 1//2 - im)
    @test table[lower][2] === 0 && table[upper][1] === 0

    blocked = perturbation(Δ * q.Z, q.X, lower; gaps=:require)
    @test collect(coefficients(blocked)) == [lower => (1,)]

    # H + gX has the g-independent eigenvectors (|0⟩ ± |1⟩)/√2.
    pair = perturbation(q.H, q.X, lower; order=2)
    @test length(pair.branches) == 2
    @test_throws ArgumentError coefficients(pair)
    for branch in pair.branches
        split = coefficients(branch.state_coefficients)
        x, y = numerical(split[lower][1]), numerical(split[upper][1])
        @test abs2(x) ≈ 1/2 && y / x ≈ numerical(branch.energy_coefficients[2])
        @test all(iszero, split[lower][2:end]) && all(iszero, split[upper][2:end])
    end
end
