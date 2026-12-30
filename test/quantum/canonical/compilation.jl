using LinearAlgebra: Diagonal, I, kron
using SparseArrays: SparseMatrixCSC, issparse, nnz, nonzeros, rowvals, sparse, spdiagm, spzeros
using Symbolics: @variables

struct UnreadableCompilationMatrix <: AbstractMatrix{Float64}
    dimension::Int
end

Base.size(matrix::UnreadableCompilationMatrix) = (matrix.dimension, matrix.dimension)
Base.getindex(::UnreadableCompilationMatrix, ::Int, ::Int) = error("dimension validation must precede matrix reads")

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
    @test compile(3 + X + B, (q, r), operators)() == 3 * kron(i2, i3) + kron(mx, i3) + kron(i2, mb)
    @test compile(X + g, (q, r), operators)(2) == kron(mx, i3) + 2 * kron(i2, i3)
    @test compile(q.I + r.I, (q, r), operators)() == 2 * kron(i2, i3)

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
    @variables EC EJ g Δ flux d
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

    flux_scale = sqrt(cospi(flux)^2 + d^2 * sinpi(flux)^2)
    flux_plan = compile(flux_scale * X, space, operators; parameters=Dict(d => 1 // 5))
    pulse = Dict(flux => (t -> t / 2))
    @test flux_plan(pulse, 0.4) ≈ sqrt(cospi(0.2)^2 + (sinpi(0.2) / 5)^2) * matrix
    @test flux_plan(pulse, 1) ≈ (1 // 5) * matrix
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
    @test named.keys == ("a", :w)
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

@testset "Compiling a shifted charge square uses the projected square" begin
    @variables ng
    space = HilbertSpace(:compile_shifted_charge; dimension=2)
    N = operator(:N, space)
    I_q = operator(identitymap(space))
    matrix_N = [0 0; 0 1]
    projected_square = [1 0; 0 3]
    operators = Dict(N => matrix_N, N^2 => projected_square)
    shifted = (N - ng * I_q)^2
    parameters = Dict(ng => missing)
    plan = compile(shifted, space, operators; parameters)
    charge_offset = 1 // 4
    expected = projected_square - 2charge_offset * matrix_N + charge_offset^2 * I
    values = Dict(ng => charge_offset)
    @test plan(values) == expected
    @test compile(shifted, space, operators; parameters=values)() == expected
    parts = compiled_terms(plan)
    @test parts.constant == projected_square
    @test parts.constant + sum(matrix * coefficient(values, 0)
                               for (matrix, coefficient) in parts.terms) == expected
    @test_throws ArgumentError compile(shifted, space, operators; parameters, max_terms=2)
end

@testset "Evaluating compiled plans into a reusable matrix" begin
    @variables g a
    space = HilbertSpace(:compile_destination; dimension=2)
    X, Z = (operator(name, space) for name in (:X, :Z))
    mx, mz = [0 1; 1 0], [1 0; 0 -1]
    operators = Dict(X => mx, Z => mz)
    plan = compile((g + im * a) * X + Z, space, operators; free_parameters=("g", a))
    buffer = fill(99.0 + 99.0im, 2, 2)

    @test evaluate!(buffer, plan, 2, 3) === buffer
    @test buffer == plan(2, 3) == (2 + 3im) * mx + mz
    numbers = Dict("g" => -2, a => 1 // 2)
    @test evaluate!(buffer, plan, numbers) === buffer
    @test buffer == plan(numbers) == (-2 + im / 2) * mx + mz
    waveforms = Dict("g" => (t -> t / 2), a => -1)
    @test evaluate!(buffer, plan, waveforms, 0.5) === buffer
    @test buffer == plan(waveforms, 0.5) == (0.25 - im) * mx + mz

    storage = fill(99.0 + 99.0im, 4, 4)
    interior = @view storage[2:3, 2:3]
    @test evaluate!(interior, plan, numbers) === interior
    @test interior == plan(numbers)
    @test storage[[1, 4], :] == fill(99.0 + 99.0im, 2, 4)
    @test storage[2:3, [1, 4]] == fill(99.0 + 99.0im, 2, 2)

    static = compile(X + 2Z, space, operators)
    @test evaluate!(buffer, static) === buffer
    @test buffer == static() == mx + 2mz
    @test evaluate!(buffer, static, Dict()) == static()
    for f in (exp, sin, cos)
        nonlinear = compile(f(g * X + im * a * Z), space, operators; free_parameters=(g, a))
        @test evaluate!(buffer, nonlinear, 0.25, 0.5) === buffer
        @test buffer ≈ nonlinear(0.25, 0.5)
    end

    fractional = compile((1 // 2) * X + g * X, space, operators)
    @test evaluate!(zeros(Int, 2, 2), fractional, 1 // 2) == mx
    @test_throws DimensionMismatch evaluate!(zeros(2, 3), plan, 2, 3)
    @test_throws ArgumentError evaluate!(buffer, plan, 2)
    @test_throws ArgumentError evaluate!(buffer, plan, waveforms)
    @test_throws InexactError evaluate!(zeros(2, 2), plan, 2, 3)
end

@testset "Fixed offsets and global scaling in compiled terms" begin
    @variables Δ g
    space = HilbertSpace(:compile_offsets; dimension=2)
    X, Y, Z = (operator(name, space) for name in (:X, :Y, :Z))
    mx, my, mz = [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1]
    operators = Dict(X => mx, Y => my, Z => mz)
    offset, scalar, energy_shift = 3 // 2, 2 - 3im, 1 // 4
    prefactor = 2 + 3im
    H = (Δ + g) * X + (prefactor * g) * Z + 3Y
    plan = compile(H, space, operators; parameters=Dict(Δ => offset), scalar, energy_shift)
    expected(g) = scalar * ((offset + g) * mx + prefactor * g * mz + 3my - energy_shift * I)
    parts = compiled_terms(plan)
    @test parts.constant == scalar * (offset * mx + 3my - energy_shift * I)
    @test Set(first.(parts.terms)) == Set((scalar * mx, (scalar * prefactor) * mz))
    for g_value in (1 // 4, -1 // 2)
        values = Dict(g => g_value)
        @test all(coefficient(values, 0) == g_value for (_, coefficient) in parts.terms)
        @test plan(values) == expected(g_value)
    end
    fixed = compile(H, space, operators; parameters=Dict(Δ => offset, g => 1 // 4), scalar, energy_shift)
    @test isempty(compiled_terms(fixed).terms)
    @test compiled_terms(fixed).constant == fixed() == expected(1 // 4)

    shifted = compile((Δ + 3g) * X, space, operators; parameters=Dict(Δ => offset))
    shifted_parts = compiled_terms(shifted)
    matrix, coefficient = only(shifted_parts.terms)
    @test shifted_parts.constant == offset * mx
    @test matrix == 3mx
    @test coefficient(Dict(g => 1 // 4), 0) == 1 // 4
    @test shifted(1 // 4) == (offset + 3 // 4) * mx

    for (expression, residual) in ((sin(Δ + g), sin(offset + 0.25)),
                                  ((Δ + g) * sin(g), (offset + 0.25) * sin(0.25)))
        nonlinear = compile(expression * X, space, operators; parameters=Dict(Δ => offset), scalar)
        terms = compiled_terms(nonlinear)
        @test iszero(terms.constant)
        matrix, coefficient = only(terms.terms)
        @test matrix == scalar * mx
        @test coefficient(Dict(g => 0.25), 0) ≈ residual
    end
end

@testset "Evaluating a compiled sum with many dynamic terms" begin
    @variables g
    dimension = 4
    term_count = 35
    space = HilbertSpace(:compile_many_terms; dimension)
    operators = [operator(Symbol(:term_, n), space) for n in 1:term_count]
    matrices = [[1 / (n + i + j) for i in 1:dimension, j in 1:dimension] for n in eachindex(operators)]
    expression = sum(sin(n * g) * op for (n, op) in enumerate(operators))
    bindings = Dict(zip(operators, matrices))
    plan = compile(expression, space, bindings)
    gate = compile(exp(-im * expression), space, bindings; storage=:dense)
    @test length(compiled_terms(plan).terms) == term_count

    buffer = zeros(dimension, dimension)
    gate_buffer = zeros(ComplexF64, dimension, dimension)
    for value in (0.125, 0.375, 0.0)
        expected = sum(sin(n * value) * matrix for (n, matrix) in enumerate(matrices))
        @test plan(value) ≈ expected
        @test evaluate!(buffer, plan, value) === buffer
        @test buffer ≈ expected
        @test gate(value) ≈ exp(-im * expected)
        @test evaluate!(gate_buffer, gate, value) === gate_buffer
        @test gate_buffer ≈ gate(value)
    end
end

@testset "Compilation checks the total dimension before reading matrices" begin
    left = HilbertSpace(:compile_limited_left; dimension=32)
    right = HilbertSpace(:compile_limited_right; dimension=32)
    X = operator(:X, left)
    @test_throws ArgumentError compile(X, (left, right), Dict(X => UnreadableCompilationMatrix(32)))

    binding = Dict(X => spdiagm(0 => ones(32)))
    plan = compile(X, (left, right), binding; max_dims=1024)
    @test plan.dimensions == (32, 32)
    @test plan() == spdiagm(0 => ones(1024))
    @test issparse(plan())
    exact_left = HilbertSpace(:compile_exact_limit_left; dimension=25)
    exact_right = HilbertSpace(:compile_exact_limit_right; dimension=40)
    identity = operator(identitymap(exact_left))
    exact = compile(identity, (exact_left, exact_right), Dict(); storage=:sparse)
    @test exact() isa SparseMatrixCSC
    @test exact() == spdiagm(0 => ones(Int, 1000))
    for invalid in (0, -1, true, 1024.0)
        @test_throws ArgumentError compile(X, left, binding; max_dims=invalid)
    end
    @test_throws ArgumentError compile(X, left, binding; storage=:unknown)
    @test_throws ArgumentError compile(X, left, Dict(X => sparse([1], [1], [Inf], 32, 32)))
    @test_throws ArgumentError compile(identity, exact_left, Dict(identity => spzeros(25, 25)))
    zero_operator = simplify(0 * X)
    @test_throws ArgumentError compile(zero_operator, left, Dict(zero_operator => binding[X]))
end

@testset "Sparse compilation preserves projected products and tensor order" begin
    @variables g
    left = HilbertSpace(:compile_sparse_left; dimension=2)
    right = HilbertSpace(:compile_sparse_right; dimension=3)
    a, B = operator(:a, left), operator(:B, right)
    matrix_a = sparse([0 1; 0 0])
    matrix_B = sparse([0 0 1; 0 2 0; 1 0 0])
    projected = spdiagm(0 => [1, 2])
    bindings = Dict(a => matrix_a, B => matrix_B, a * a' => projected)
    H = g * a * B * a' + a'
    identity3 = spdiagm(0 => ones(Int, 3))
    constant = kron(matrix_a', identity3)
    driven = kron(projected, matrix_B)
    plan = compile(H, (left, right), bindings)
    @test plan(2) isa SparseMatrixCSC
    @test plan(2) == constant + 2driven
    reversed = compile(H, (right, left), bindings; storage=:sparse)
    @test reversed(2) == kron(identity3, matrix_a') + 2kron(matrix_B, projected)
    fallback = compile(H, (left, right), Dict(a => matrix_a, B => matrix_B))
    @test fallback(2) == constant + 2kron(matrix_a * matrix_a', matrix_B)

    dense = compile(H, (left, right), bindings; storage=:dense)
    @test dense(2) isa Matrix
    @test dense(2) == plan(2)
    mixed = merge(bindings, Dict(B => Matrix(matrix_B)))
    @test compile(H, (left, right), mixed)(2) isa Matrix
    @test compile(H, (left, right), mixed; storage=:sparse)(2) isa SparseMatrixCSC
    @test_throws ArgumentError compile(exp(g * (a * a')), left, Dict(a * a' => projected); storage=:sparse)

    parts = compiled_terms(plan)
    term_matrix, coefficient = only(parts.terms)
    @test parts.constant isa SparseMatrixCSC
    @test term_matrix isa SparseMatrixCSC
    @test parts.constant == constant
    @test term_matrix == driven
    @test coefficient(Dict(g => (t -> t - 1)), 2) == 1
    matrix_a[1, 2] = 9
    projected[1, 1] = 9
    parts.constant[2, 1] = 8
    term_matrix[1, 3] = 8
    output = plan(2)
    output[1, 3] = 7
    @test plan(2) == constant + 2driven

    buffer = spzeros(Float64, 6, 6)
    buffer[1, 1] = 10
    dense_buffer = zeros(6, 6)
    waveform = Dict(g => (t -> t - 1))
    evaluate!(buffer, plan, waveform, 2)
    stored_values, stored_rows = nonzeros(buffer), rowvals(buffer)
    for t in (2, 1, 0, 2)
        expected = constant + (t - 1) * driven
        @test plan(waveform, t) == expected
        @test evaluate!(buffer, plan, waveform, t) === buffer
        @test buffer == expected
        @test buffer[1, 1] == 0
        @test nnz(buffer) == nnz(constant + driven)
        @test nonzeros(buffer) === stored_values && rowvals(buffer) === stored_rows
        @test evaluate!(dense_buffer, plan, waveform, t) == expected
    end
end

@testset "Sparse Hermiticity cleanup keeps sparse matrices" begin
    @variables g
    space = HilbertSpace(:compile_sparse_cleanup; dimension=2)
    X = operator(:X, space)
    matrix = sparse(ComplexF64[(1 + 4e-7im) 0; 0 (2 - 4e-7im)])
    cleaned = spdiagm(0 => [1, 2])
    unchecked = compile((1 + g) * X, space, Dict(X => matrix))
    retained = compile((1 + g) * X, space, Dict(X => matrix); herm_check=1.3e-6)
    checked = compile((1 + g) * X, space, Dict(X => matrix); herm_check=2e-6)
    @test unchecked(2) == 3matrix
    @test retained(2) isa SparseMatrixCSC
    @test retained(2) == 3matrix
    @test checked(2) == 3cleaned
    parts = compiled_terms(checked)
    @test parts.constant isa SparseMatrixCSC
    @test first(only(parts.terms)) isa SparseMatrixCSC
    @test parts.constant == first(only(parts.terms)) == cleaned
    @test matrix[1, 1] == 1 + 4e-7im
end
