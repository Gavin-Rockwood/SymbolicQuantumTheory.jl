# Run separately with SymbolicQuantumTheory and QuantumToolbox in the active environment.
# julia --project=/path/to/environment test/quantum/canonical/compilation_quantumtoolbox.jl
using Test
using LinearAlgebra: kron
using SparseArrays: issparse, sparse, spdiagm, spzeros
using SymbolicQuantumTheory
using SymbolicQuantumTheory: compile
using SymbolicQuantumTheory.Symbolics: @variables
import QuantumToolbox as QT

@testset "Compiling native QuantumToolbox operators" begin
    @variables g
    left = HilbertSpace(:compile_qt_left; dimension=2)
    right = HilbertSpace(:compile_qt_right; dimension=3)
    A, B = operator(:A, left), operator(:B, right)
    ma = sparse(ComplexF64[0 1; 1 0])
    mb = sparse(ComplexF64[0 0 im; 0 2 0; -im 0 0])
    qa, qb = QT.Qobj(ma), QT.Qobj(mb)
    operators = Dict(A => qa, B => qb)
    H = A + g * A * B
    plan = compile(H, (left, right), operators)
    dims = ([2, 3], [2, 3])
    constant = kron(ma, spdiagm(0 => ones(3)))
    driven = kron(ma, mb)
    waveform = Dict(g => (t -> t / 2))
    result = plan(waveform, 2)
    @test result isa QT.QuantumObject
    @test result.dims == dims
    @test issparse(result.data)
    @test result.data == constant + driven

    reversed = compile(H, (right, left), operators)
    @test reversed(1).dims == ([3, 2], [3, 2])
    @test reversed(1).data == kron(spdiagm(0 => ones(3)), ma) + kron(mb, ma)
    mixed = compile(H, (left, right), Dict(A => qa, B => Matrix(mb)))
    @test mixed(1) isa QT.QuantumObject
    @test mixed(1).data isa Matrix
    @test mixed(1).data == result.data
    raw = compile(H, (left, right), Dict(A => ma, B => mb))
    @test raw(1) isa AbstractMatrix && issparse(raw(1))
    @test raw(1) == result.data
    @test compiled_terms(raw).constant isa AbstractMatrix
    @test_throws ArgumentError compile(H, (left, right), operators; max_dims=5)

    gate = compile(exp((-im * g) * A), left, Dict(A => qa); storage=:dense)(0.25)
    @test gate isa QT.QuantumObject
    @test gate.dims == ([2], [2])
    @test gate.data isa Matrix
    @test gate.data ≈ exp(-0.25im * Matrix(ma))

    parts = compiled_terms(plan)
    term_matrix, coefficient = only(parts.terms)
    @test parts.constant isa QT.QuantumObject && term_matrix isa QT.QuantumObject
    @test parts.constant.dims == term_matrix.dims == dims
    @test issparse(parts.constant.data) && issparse(term_matrix.data)
    @test parts.constant.data == constant
    @test term_matrix.data == driven
    @test coefficient(waveform, 2) == 1
    evolution = QT.QobjEvo((parts.constant, parts.terms...))
    @test evolution(waveform, 2).data ≈ result.data

    destination = QT.Qobj(spzeros(ComplexF64, 6, 6); dims=((2, 3), (2, 3)))
    @test evaluate!(destination, plan, waveform, 2) === destination
    @test destination.data == result.data
    @test evaluate!(destination, plan, waveform, 0).data == constant
    @test evaluate!(zeros(ComplexF64, 6, 6), plan, 1) == result.data
    parts.constant.data[1, 4] = 8
    term_matrix.data[1, 6] = 9
    qa.data[1, 2] = 7
    @test plan(1).data == constant + driven

    wrong_order = QT.Qobj(spzeros(ComplexF64, 6, 6); dims=((3, 2), (3, 2)))
    @test_throws DimensionMismatch evaluate!(wrong_order, plan, 1)
    @test_throws ArgumentError evaluate!(QT.Qobj(zeros(ComplexF64, 6)), plan, 1)
    @test_throws ArgumentError compile(A, left, Dict(A => QT.Qobj(ComplexF64[1, 0])))
    @test_throws DimensionMismatch compile(A, left, Dict(A => QT.Qobj(spzeros(ComplexF64, 3, 3))))
end

@testset "QobjEvo from a projected charge square" begin
    @variables ng
    space = HilbertSpace(:compile_qt_projected_charge; dimension=6)
    N, identity = operator(:N, space), operator(identitymap(space))
    expression = (N - ng * identity)^2
    dims = ([2, 3], [2, 3])
    native(matrix) = QT.Qobj(matrix; dims=((2, 3), (2, 3)))
    waveform = Dict(ng => (t -> t / 2 - 1))
    unit = spdiagm(0 => ones(Int, 6))

    for type in (Int, ComplexF32, ComplexF64)
        charge = spdiagm(0 => type[-2, -1, 0, 1, 2, 3])
        correction = type[1, 2, 1, 2, 1, 2]
        if type <: Complex
            correction[1] += 4e-7im
            correction[2] -= 4e-7im
        end
        projected_square = charge^2 + spdiagm(0 => correction)
        @test projected_square != charge^2
        bindings = Dict(N => native(charge), N^2 => native(projected_square))
        for threshold in (0, 2e-6)
            plan = compile(expression, space, bindings; herm_check=threshold)
            parts = compiled_terms(plan)
            expected_type = type === Int ? ComplexF64 : type
            @test eltype(parts.constant.data) === expected_type
            @test issparse(parts.constant.data) && parts.constant.dims == dims
            @test all(parts.terms) do (matrix, _)
                issparse(matrix.data) && matrix.dims == dims && eltype(matrix.data) === expected_type
            end
            evolution = QT.QobjEvo((parts.constant, parts.terms...))
            square = iszero(threshold) ? projected_square : (projected_square + projected_square') / 2
            for time in (1.0, 2.0, 3.5)
                offset = waveform[ng](time)
                expected = square - 2offset * charge + offset^2 * unit
                @test evolution(waveform, time).data ≈ expected
                @test plan(waveform, time).data ≈ expected
            end
        end
    end

    integer_binding = Dict(N => native(unit))
    static = compile(N, space, integer_binding)
    @test eltype(compiled_terms(static).constant.data) === Int
    @test eltype(static().data) === Int
    driven = compile((ng + im * ng^2) * N, space, integer_binding)
    @test eltype(driven(1 // 2).data) === Complex{Rational{Int}}
    parts = compiled_terms(driven)
    @test QT.QobjEvo((parts.constant, parts.terms...))(waveform, 1.0).data ≈ driven(waveform, 1.0).data
end

@testset "Preserving local QuantumToolbox tensor dimensions" begin
    local_space = HilbertSpace(:compile_qt_local_tensor; dimension=6)
    raw_space = HilbertSpace(:compile_qt_raw_axis; dimension=2)
    spectator = HilbertSpace(:compile_qt_spectator; dimension=4)
    A, C = (operator(name, local_space) for name in (:A, :C))
    B = operator(:B, raw_space)
    ma = spdiagm(0 => ComplexF64[1, 2, 3, 4, 5, 6])
    mb = sparse(ComplexF64[0 1; 1 0])
    qa = QT.Qobj(ma; dims=((2, 3), (2, 3)))
    layout = (raw_space, local_space, spectator)
    result = compile(A * B, layout, Dict(A => qa, B => mb))()
    @test result.dims == ([2, 2, 3, 4], [2, 2, 3, 4])
    @test result.data == kron(mb, ma, spdiagm(0 => ones(4)))

    incompatible = QT.Qobj(ma; dims=((3, 2), (3, 2)))
    @test_throws DimensionMismatch compile(A + C, local_space, Dict(A => qa, C => incompatible))
end

if Base.find_package("SciMLBase") !== nothing && Base.find_package("OrdinaryDiffEqTsit5") !== nothing
    import SciMLBase, OrdinaryDiffEqTsit5

    @testset "Compiling held integrals with QuantumToolbox" begin
        @variables t ω
        local_space = HilbertSpace(:integral_qt_local_tensor; dimension=6)
        other_space = HilbertSpace(:integral_qt_other_axis; dimension=2)
        N = operator(:N, local_space)
        X = operator(:X, other_space)
        n_matrix = spdiagm(0 => ComplexF64[1, 2, 3, 4, 5, 6])
        projected_square = n_matrix^2 + spdiagm(0 => ones(ComplexF64, 6))
        x_matrix = sparse(ComplexF64[0 1; 1 0])
        local_dims = ((2, 3), (2, 3))
        layout = (other_space, local_space)
        bindings = Dict(N => QT.Qobj(n_matrix; dims=local_dims),
                        N^2 => QT.Qobj(projected_square; dims=local_dims), X => QT.Qobj(x_matrix))
        a, b, phase = 0.37, 1.83, 0.42
        generator = integral((-im * cos(ω * t + phase)) * N^2 * X, t, (a, b))
        options = (; method=:adaptive, abstol=1e-12, reltol=1e-10)
        plan = compile(generator, layout, bindings; storage=:sparse, integrator=options)
        gate = compile(exp(generator), layout, bindings; storage=:dense, integrator=options)
        expected_dims = ([2, 2, 3], [2, 2, 3])
        destination = QT.Qobj(spzeros(ComplexF64, 12, 12); dims=((2, 2, 3), (2, 2, 3)))

        for frequency in (0.8, 3.2)
            coefficient = (sin(frequency * b + phase) - sin(frequency * a + phase)) / frequency
            expected = -im * coefficient * kron(x_matrix, projected_square)
            result = plan(frequency)
            @test result isa QT.QuantumObject
            @test result.dims == expected_dims
            @test issparse(result.data)
            @test result.data ≈ expected atol=1e-9
            @test evaluate!(destination, plan, frequency) === destination
            @test destination.data ≈ expected atol=1e-9

            unitary = gate(Dict(ω => frequency))
            @test unitary.dims == expected_dims
            @test unitary.data isa Matrix
            @test unitary.data ≈ exp(Matrix(expected)) atol=1e-9
        end
    end
end

@testset "Numerical operators are ready for the QuantumToolbox solver" begin
    @variables t gap drive calibration inactive
    q = HilbertSpace(:numeric_qt; dimension=2)
    X, Z = operator(:X, q), operator(:Z, q)
    ψ = ket(:ψ, q)
    x, z = QT.sigmax(), QT.sigmaz()
    bindings = Dict(X => x, Z => z, ψ => QT.basis(2, 0))
    H = 5 + gap * Z + (calibration + drive * cos(t)) * X
    refs = Dict(gap => 3, calibration => 2, inactive => 42)
    evolution = to_numeric(H, bindings, refs; time=t, scalar=1//2)
    @test evolution isa QT.QuantumObjectEvolution
    @test evolution(Dict(drive => 4), 0.25) ≈ (5QT.qeye(2) + 3z + (2 + 4cos(0.25)) * x) / 2
    no_time = to_numeric(gap * Z + drive * X, bindings, refs; scalar=2)
    @test no_time(Dict(drive => 4), 0.25) ≈ 2 * (3z + 4x)
    timed = to_numeric(cos(t) * X, bindings; time=t)
    @test timed(nothing, 0.25) ≈ cos(0.25) * x
    fixed = to_numeric(gap * Z, bindings, refs; time=t, scalar=1//2)
    @test QT.isoper(fixed)
    @test fixed ≈ 1.5z
end

@testset "Fixed factors are packed into QuantumToolbox matrices" begin
    @variables α β g
    space = HilbertSpace(:numeric_qt_fixed_factors; dimension=2)
    X, Z = operator(:X, space), operator(:Z, space)
    x, z = QT.sigmax(), QT.sigmaz()
    H = α * X + (β * g / 2) * Z
    refs = Dict(α => 3, β => 5)
    plan = compile(H, space, Dict(X => x, Z => z); parameters=refs, scalar=2π, storage=:sparse)
    (; constant, terms) = compiled_terms(plan)
    matrix, coefficient = only(terms)
    @test constant.data ≈ 6π * x.data
    @test matrix.data ≈ 5π * z.data
    @test coefficient(Dict(g => 0.18), 0.4) == 0.18

    bindings = Dict(X => sparse(x.data), Z => sparse(z.data))
    evolution = to_numeric(H, bindings, refs; scalar=2π, storage=:sparse)
    result = evolution(Dict(g => 0.18), 0.4)
    @test issparse(result.data)
    @test result.data ≈ 6π * x.data + 0.9π * z.data
end

@testset "Native numerical objects retain precision with exact coefficients" begin
    @variables g t
    q = HilbertSpace(:native_numeric_precision; dimension=2)
    X, ψ = operator(:X, q), ket(:ψ, q)
    rational = big(1)//big(7)
    for T in (Float32, Float64, BigFloat)
        matrix = sparse(Complex{T}[0 1; 1 0])
        op = QT.QuantumObject(matrix; type=QT.Operator())
        state = QT.QuantumObject(Complex{T}[1, 0]; type=QT.Ket())
        bindings = Dict(X => op, ψ => state)
        fixed = Dict(g => T(2))
        fixed_op = to_numeric((sqrt(g) + rational) * X, bindings, fixed)
        @test eltype(fixed_op.data) === Complex{T}
        @test issparse(fixed_op.data)
        fixed_ψ = to_numeric((sqrt(g) + rational) * ψ, bindings, fixed)
        @test eltype(fixed_ψ.data) === Complex{T}
        evolution = to_numeric((g + rational * cos(t)) * X, bindings; time=t)
        sample = evolution(Dict(g => 2.0), 0.25)
        @test eltype(sample.data) === Complex{T}
        @test sample.data ≈ (T(2) + T(rational) * cos(T(0.25))) * matrix
        waveform = evolution(Dict(g => (t::Float64) -> 2t), 0.25)
        @test waveform.data ≈ (T(0.5) + T(rational) * cos(T(0.25))) * matrix
    end
end

@testset "Prepared operator evolution refreshes fixed values and runtime slots" begin
    @variables g h t
    space = HilbertSpace(:prepared_qt_operator; dimension=2)
    X = operator(:X, space)
    matrix = Float32[0 1; 1 0]
    bindings = Dict(X => QT.Qobj(matrix))
    H = (g + h*t) * X + 1
    plan = SymbolicQuantumTheory.prepare_numeric_operator(H, (space,), bindings;
        parameters=(h, g, t), time=t, scalar=2f0, energy_shift=1)
    evo = plan((3f0, missing, missing))
    @test evo isa QT.QobjEvo
    @test evo(Dict(g => 2f0), 0.5f0).data ≈ 7f0 * matrix
    @test plan((5f0, 2f0, missing))(0.5f0).data ≈ 9f0 * matrix
    @test evo(Dict(g => 2f0), 0.5f0).data ≈ 7f0 * matrix
    @test_throws ArgumentError plan((3f0, 2f0, 0.5f0))

    evaluate = prepare_numeric(H, bindings, Dict(h => 3f0); time=t, scalar=2f0, energy_shift=1)
    initial = evaluate()
    @test initial(Dict(g => 2f0), 0.5f0).data ≈ 7f0 * matrix
    @test evaluate(Dict(:h => 5f0, g => 2f0))(0.5f0).data ≈ 9f0 * matrix

    # A fixed zero can make a nonlinear expression constant before QT lowering.
    constant = to_numeric(exp(g*h*X), bindings, Dict(g => 0f0))
    @test constant isa QT.QobjEvo
    @test constant(Dict(h => 1f0), 0.5f0).data == [1 0; 0 1]
end
