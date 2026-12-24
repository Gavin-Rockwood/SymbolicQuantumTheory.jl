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

@testset "Fixed references, waveform inputs, and compiled terms" begin
    @variables g a w
    space = HilbertSpace(:compile_controls; dimension=2)
    X, Y, Z = (operator(name, space) for name in (:X, :Y, :Z))
    mx, my, mz = [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1]
    operators = Dict(X => mx, Y => my, Z => mz)
    H = 3g * sin(2a) * X + w * Z + 2Y
    references = Dict("g" => 2, :a => missing)
    expected(a, w) = 6sin(2a) * mx + w * mz + 2my

    inferred = compile(H, space, operators; parameters=references)
    @test inferred.parameters == (a, w)
    @test inferred.keys == (:a, w)
    @test inferred(Dict(:a => 0.2, w => 1.5)) ≈ expected(0.2, 1.5)

    named = compile(H, space, operators; parameters=references, free_parameters=("a", :w))
    @test named.parameters == (a, w)
    @test named.keys === ("a", :w)
    numbers = Dict("a" => 0.2, :w => 1.5)
    waveforms = Dict("a" => (t -> t / 2), :w => 1.5)
    @test named(0.2, 1.5) ≈ expected(0.2, 1.5)
    @test named(numbers) ≈ named(waveforms, 0.4)
    @test named(waveforms, 0.8) ≈ expected(0.4, 1.5)
    @test_throws ArgumentError named(Dict(:a => 0.2, :w => 1.5))
    @test_throws ArgumentError named(waveforms)

    parts = compiled_terms(named)
    @test parts.constant == 2my
    @test length(parts.terms) == 2
    _, coefficient = only(filter(term -> first(term) == 6mx, parts.terms))
    @test coefficient(Dict("a" => (t -> t / 2)), 0.4) ≈ sin(0.4)
    reconstructed = parts.constant + sum(matrix * coefficient(waveforms, 0.4)
                                         for (matrix, coefficient) in parts.terms)
    @test reconstructed ≈ named(waveforms, 0.4)

    numeric = compile(H, space, operators; parameters=references,
                      free_parameters=("a", :w), auto_time_dependence=false)
    @test numeric(numbers, 0.4) ≈ expected(0.2, 1.5)
    @test_throws ArgumentError numeric(waveforms, 0.4)

    fixed = compile(g * X, space, operators; parameters=Dict(:g => 2))
    @test fixed() == fixed(Dict()) == 2mx
    @test isempty(fixed.parameters) && isempty(fixed.keys)
    override = compile(g * X, space, operators; parameters=Dict(:g => 2), free_parameters=(g,))
    @test override(Dict(g => 3)) == 3mx
    @test_throws ArgumentError compile(H, space, operators; parameters=references, free_parameters=("a",))
    @test_throws ArgumentError compile(g * X, space, operators; parameters=Dict(g => missing), free_parameters=())
    @test_throws ArgumentError compile(g * X, space, operators; free_parameters=("g", g))
    @test_throws ArgumentError compile(g * X, space, operators; free_parameters=("unrecognized",))
    @test_throws ArgumentError compile(g * X, space, operators; parameters=Dict(:g => Inf))

    scalar, energy_shift = 2 + 3im, 3 // 2
    scaled = compile(H, space, operators; parameters=references, free_parameters=("a", :w), scalar, energy_shift)
    @test scaled(waveforms, 0.4) ≈ scalar * (expected(0.2, 1.5) - energy_shift * I)
    @test compiled_terms(scaled).constant == scalar * (2my - energy_shift * I)

    for (expression, factor, residual) in ((3a / g, 3 // 2, 0.3), (-g * a, -2, 0.3),
                                           (sin(g * a), 1, sin(0.6)), ((g + a) * a, 1, 2.3 * 0.3))
        term = compile(expression * X, space, operators; parameters=Dict(g => 2), auto_time_dependence=false)
        matrix, callback = only(compiled_terms(term).terms)
        @test matrix == factor * mx
        @test callback(Dict(a => 0.3), 0.7) ≈ residual
    end

    nonlinear = compile(exp(a * X + w * Z), space, operators)
    @test nonlinear(Dict(a => 0.2, w => 1.5)) ≈ exp(0.2mx + 1.5mz)
    @test_throws ArgumentError compiled_terms(nonlinear)
    @test_throws ArgumentError compile(exp(a * X + w * Z), space, operators; herm_check=1e-9)
end

@testset "Hermiticity cleanup uses trace norm after scaling" begin
    @variables a
    space = HilbertSpace(:compile_hermiticity; dimension=2)
    X, Z = (operator(name, space) for name in (:X, :Z))
    almost = ComplexF64[(1 + 4e-7im) 0; 0 (2 - 4e-7im)]
    cleaned = [1 0; 0 2]
    operators = Dict(X => almost, Z => almost)
    @test compile(X, space, operators)() == almost
    # The defect has trace norm 1.6e-6 and smaller spectral and Frobenius norms.
    @test compile(X, space, operators; herm_check=1.3e-6)() == almost
    @test compile(X, space, operators; herm_check=2e-6)() == cleaned
    @test compile(X + Z, space, operators; herm_check=2e-6)() == 2almost

    H = Z + (1e-5 * a) * X
    plan = compile(H, space, operators; herm_check=1.3e-6)
    parts = compiled_terms(plan)
    @test parts.constant == almost
    @test first(only(parts.terms)) == 1e-5 * cleaned
    @test plan(Dict(a => 1e6)) ≈ almost + 10cleaned
    larger = compile(H, space, operators; herm_check=1.3e-6, scalar=1e6)
    @test compiled_terms(larger).constant == 1e6 * almost
    @test first(only(compiled_terms(larger).terms)) ≈ 10almost
    @test almost[1, 1] == 1 + 4e-7im
    @test_throws ArgumentError compile(X, space, operators; herm_check=-1)
end
