using LinearAlgebra: Diagonal, I, kron
using Symbolics: @variables

@testset "Compiling numerical operators with an ordered layout" begin
    @variables g w t
    @algebra CompileQubit HilbertSpace(:compile_qubit; dimension=2) begin
        @hermitian X Z
        @operator a
        @operator R(k)
    end
    @algebra CompileTriplet HilbertSpace(:compile_triplet) begin
        @operator B C
    end
    q, r = CompileQubit, CompileTriplet
    (; X, Z, a, R) = q
    (; B, C) = r

    mx, mz = [0 1; 1 0], [1 0; 0 -1]
    mb = ComplexF64[0 1 0; 0 0 2im; 0 0 0]
    mc = Diagonal([1, 2, 4])
    i2, i3 = Matrix{Int}(I, 2, 2), Matrix{Int}(I, 3, 3)
    operators = Dict(X => mx, Z => mz, B => mb, C => mc)
    expr = (g + im * w) * X * Z * B - (7 // 2) * Z * X - B' + w^2 * C
    reference(g, w) = (g + im * w) * kron(mx * mz, mb) - (7 // 2) * kron(mz * mx, i3) -
                      kron(i2, mb') + w^2 * kron(i2, mc)
    plan = compile(expr, (q, r), operators)
    @test plan.parameters == (g, w)
    @test plan.spaces == (q.space, r.space)
    @test plan.dimensions == (2, 3)
    @test plan(2, 3) == reference(2, 3)
    @test plan(Dict(w => 3, g => 2)) == reference(2, 3)
    @test plan(1 // 2, -2) == reference(1 // 2, -2)

    manual = compile(expr, [q.space, r.space], operators; parameters=(w, g))
    @test manual.parameters == (w, g)
    @test manual(3, 2) == plan(2, 3)
    reversed = compile(expr, (r.space, q.space), operators)
    @test reversed.dimensions == (3, 2)
    permutation = [1, 4, 2, 5, 3, 6]
    @test reversed(2, 3) == plan(2, 3)[permutation, permutation]

    local_operators = Dict(X => mx, Z => mz)
    word = compile(-(X * Z) + (X + Z)^2, q.space, local_operators)
    @test isempty(word.parameters)
    @test word() == -(mx * mz) + (mx + mz)^2
    @test compile(Z * X, q, local_operators)() != compile(X * Z, q, local_operators)()
    @test compile(R(2), q, Dict(R(2) => mz))() == mz

    spectator = HilbertSpace(:compile_spectator; dimension=3)
    identity = operator(identitymap(q.space))
    @test compile(identity, (q.space, spectator), Dict())() == kron(i2, i3)
    @test compile(X, (q.space, spectator), local_operators)() == kron(mx, i3)

    for f in (exp, sin, cos)
        function_plan = compile(f(g * X + im * w * Z), q, local_operators)
        @test function_plan(0.25, 0.5) ≈ f(0.25 * mx + 0.5im * mz)
    end

    source = copy(mx)
    snapshot = compile(X, q, Dict(X => source))
    source[1, 1] = 99
    output = snapshot()
    output[1, 1] = 42
    @test snapshot() == mx
    @test snapshot() !== output

    # The complete two-level compression of a*a' includes the transition
    # through the level above the cutoff, unlike multiplying the compressed factors.
    ma = [0 1; 0 0]
    maa = Diagonal([1, 2])
    neighbor = CompileQubit(:compile_neighbor)
    local_word = g * a * neighbor.X * a'
    atomic = Dict(a => ma, neighbor.X => mx)
    complete = merge(atomic, Dict(a * a' => maa))
    @test compile(local_word, (q, neighbor), complete)(2) == 2 * kron(maa, mx)
    @test compile(local_word, (q, neighbor), atomic)(2) == 2 * kron(ma * ma', mx)

    @test_throws ArgumentError compile(g * X, q, local_operators; parameters=(g, w))
    @test_throws ArgumentError compile(g * X, q, local_operators; parameters=(g, g))
    @test_throws ArgumentError compile(g * X, q, local_operators; parameters=(g + w,))
    @test_throws ArgumentError plan(1)
    @test_throws ArgumentError plan(Dict(g => 1))
    @test_throws ArgumentError plan(Dict(g => 1, w => 2, t => 3))
    @test_throws ArgumentError plan("invalid", 2)
    @test_throws ArgumentError compile(X, q, Dict())
    @test_throws ArgumentError compile(integral(t * X, t, (0, g)), q, local_operators)
    @test_throws ArgumentError compile(propagator(X, (0, g); time=t), q, local_operators)
    @test_throws ArgumentError compile(guarded_divide(1, g) * X, q, local_operators)
    @test_throws ArgumentError compile(X, (q, q.space), local_operators)
    @test_throws ArgumentError compile(X, (q, r.space), local_operators)
    @test_throws DimensionMismatch compile(X * B, q, Dict(X => mx))
    @test_throws DimensionMismatch compile(X, q, Dict(X => ones(2, 3)))
    @test_throws DimensionMismatch compile(X, q, Dict(X => ones(3, 3)))
    @test_throws ArgumentError compile(ket(:state, q.space), q, local_operators)
    @test_throws ArgumentError compile(X, q, Dict(X => [0 Inf; 0 0]))
    @test_throws ArgumentError compile(X, q, Dict(X => [0 g; 0 0]))
end

@testset "Compiling real calibration coefficients" begin
    @variables EC EJ g Δ
    space = HilbertSpace(:compile_calibration; dimension=2)
    X = operator(:X, space)
    matrix = [0 1; 1 0]
    operators = Dict(X => matrix)
    domain_error = Union{ArgumentError,DomainError,DivideError}

    frequency = compile((sqrt(8EC * EJ) - EC) * X, space, operators; parameters=(EC, EJ))
    @test frequency(1 // 4, 20) ≈ (sqrt(40) - 1 // 4) * matrix
    @test_throws domain_error frequency(1.0, -1.0)

    shift = compile((g^2 / Δ) * X, space, operators; parameters=(g, Δ))
    @test shift(3 // 2, 3) ≈ (3 // 4) * matrix
    @test shift(1, -2) ≈ (-1 // 2) * matrix
    @test_throws domain_error shift(1.0, 0.0)

    scale = compile((EC / EJ)^(1 // 4) * X, space, operators; parameters=(EC, EJ))
    @test scale(1, 16) ≈ (1 // 2) * matrix
    @test_throws domain_error scale(-1.0, 16.0)
    @test_throws domain_error scale(1.0, 0.0)
end

@testset "Compiling an evaluated Magnus gate" begin
    @variables t T g
    @algebra CompileRamp HilbertSpace(:compile_ramp; dimension=2) begin
        @hermitian X Z
    end
    mx, mz = [0 1; 1 0], [1 0; 0 -1]
    H = g * CompileRamp.X + t * CompileRamp.Z
    held = propagator(H, (0, T); time=t)
    gate = evaluate_integrals(magnus(held; order=2))
    operators = Dict(CompileRamp.X => mx, CompileRamp.Z => mz)
    plan = compile(gate, CompileRamp, operators; parameters=(g, T))
    for (amplitude, duration) in ((1 // 2, 1 // 4), (3 // 4, 1 // 2))
        first_order = -im * (amplitude * duration * mx + duration^2 / 2 * mz)
        second_order = (amplitude * duration^3 / 12) * (mx * mz - mz * mx)
        @test plan(amplitude, duration) ≈ exp(ComplexF64.(first_order + second_order))
    end
end
