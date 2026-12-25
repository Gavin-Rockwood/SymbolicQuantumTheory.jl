using Test
using LinearAlgebra: I, kron, norm
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Gate subdivision" begin
    sqt = SymbolicQuantumTheory
    @variables t start stop amplitude
    @algebra SubdivisionQubit HilbertSpace(:subdivision_qubit; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
    end
    q = SubdivisionQubit
    x = ComplexF64[0 1; 1 0]
    y = ComplexF64[0 -im; im 0]
    z = ComplexF64[1 0; 0 -1]
    unit = Matrix{ComplexF64}(I, 2, 2)
    operators = Dict(q.X => x, q.Y => y, q.Z => z)
    a, b, g = 0.29, 1.83, 0.63
    hbar, drift, ω, phase = 3 // 2, 0.23, 2.9, 0.41
    angle(time) = ω*time + phase
    H = drift*q.Z + amplitude * (cos(angle(t))*q.X + sin(angle(t))*q.Y)
    pulse = propagator(H, (start, stop); time=t, hbar)
    fourth = compile(commutator_free(pulse; order=4), q, operators;
                     free_parameters=(start, stop, amplitude), storage=:dense)
    rotation(time) = exp((-im * angle(time) / 2) * z)
    exact(l, r, strength) =
        rotation(r) * exp((-im * (r-l) / hbar) * ((drift - hbar*ω/2) * z + strength*x)) * rotation(l)'
    reference = exact(a, b, g)

    @testset "Fixed compiled steps use absolute endpoints" begin
        n = 8
        grid = range(a, b; length=n+1)
        manual = foldl(1:n; init=unit) do gate, i
            fourth(grid[i], grid[i+1], g) * gate
        end
        fixed = propagate(fourth, (a, b), g; steps=n, diagnostics=true)
        @test fixed.gate ≈ manual atol=1e-13
        @test propagate(fourth, (a, b), g; steps=n) ≈ fixed.gate atol=1e-13
        @test propagate(fourth, (b, a), g; steps=n) ≈ fixed.gate' atol=1e-12
        @test fixed.gate' * fixed.gate ≈ unit atol=1e-12
        @test norm(fixed.gate - reference) < 2e-5
        @test norm(propagate(fourth, (a, b), g; steps=2n) - reference) <
              norm(fixed.gate - reference) / 12
        @test fixed.stats.accepted == fixed.stats.evaluations == n
        @test fixed.stats.rejected == fixed.stats.max_discrepancy == 0
        @test fixed.stats.exponentials == 2n
        @test fixed.stats.scalar_solves == fixed.stats.solver_steps == 0
    end

    @testset "Small dense compiled propagation" begin
        spectator = HilbertSpace(:small_compiled_spectator; dimension=2)
        formula = commutator_free(pulse; order=4)
        step = compile(formula, (q.space, spectator), operators;
                       free_parameters=(start, stop, amplitude), storage=:dense)
        steps = 64
        grid = range(a, b; length=steps+1)
        manual = foldl(1:steps; init=Matrix{ComplexF64}(I, 4, 4)) do gate, i
            step(grid[i], grid[i+1], g) * gate
        end
        measured = propagate(step, (a, b), g; steps, diagnostics=true)
        @test measured.gate isa Matrix{ComplexF64}
        @test measured.gate ≈ manual atol=1e-12
        @test measured.stats.exponentials == 2steps
        @test measured.stats.scalar_solves == measured.stats.solver_steps == 0

        function fixed_allocations(plan, interval, strength, steps)
            propagate(plan, interval, strength; steps)
            return @allocated propagate(plan, interval, strength; steps)
        end
        short_bytes = fixed_allocations(step, (a, b), g, 8)
        long_bytes = fixed_allocations(step, (a, b), g, 128)
        @test long_bytes < short_bytes + 32 * 1024

        larger_spectator = HilbertSpace(:larger_compiled_spectator; dimension=3)
        larger_step = compile(formula, (q.space, larger_spectator), operators;
                              free_parameters=(start, stop, amplitude), storage=:dense)
        fallback = propagate(larger_step, (a, b), g; steps, diagnostics=true)
        @test fallback.gate isa Matrix{ComplexF64}
        @test fallback.gate ≈ kron(propagate(fourth, (a, b), g; steps), Matrix(I, 3, 3)) atol=1e-12
        @test fallback.stats.exponentials == measured.stats.exponentials

        qt_extension = Base.get_extension(sqt, :SymbolicQuantumTheoryQuantumToolboxExt)
        if qt_extension !== nothing
            qt = qt_extension.QT
            native_operators = Dict(op => qt.Qobj(matrix) for (op, matrix) in operators)
            native_step = compile(formula, (q.space, spectator), native_operators;
                                  free_parameters=(start, stop, amplitude), storage=:dense)
            native = propagate(native_step, (a, b), g; steps, diagnostics=true)
            @test native.gate isa qt.QuantumObject
            @test native.gate.dims == ([2, 2], [2, 2])
            @test native.gate.data ≈ measured.gate atol=1e-12
            @test native.stats.exponentials == measured.stats.exponentials
        end
    end

    @testset "Nearly degenerate complex matrix exponential" begin
        @algebra NearlyDegenerateStep HilbertSpace(:nearly_degenerate_step; dimension=2) begin
            @operator A
        end
        model = NearlyDegenerateStep
        diagonal = 0.3 + 0.6im
        matrix = ComplexF64[diagonal 0.9; 0 diagonal+1e-12]
        step = compile(exp((stop - start) * model.A), model, Dict(model.A => matrix);
                       free_parameters=(start, stop), storage=:dense)
        result = propagate(step, (0.0, 1.0); diagnostics=true)
        @test result.gate ≈ exp(matrix) atol=1e-12 rtol=0
        @test result.stats.exponentials == 1
    end

    @testset "Declared boundaries and multiplication order" begin
        cut = 0.81
        visits = Tuple{Float64,Float64}[]
        function switched(left, right)
            push!(visits, (left, right))
            @test !(min(left, right) < cut < max(left, right))
            axis = (left + right)/2 < cut ? x : z
            return exp((-im * (right-left)) * axis)
        end
        partition = (b, cut, a, cut, a-1, b+1)
        piecewise = exp((-im * (b-cut))*z) * exp((-im * (cut-a))*x)
        result = propagate(switched, (a, b); steps=2, boundaries=partition, diagnostics=true)
        middle = range(a, b; length=3)[2]
        @test visits == [(a, cut), (cut, middle), (middle, b)]
        @test result.gate ≈ piecewise atol=1e-12
        @test result.stats.accepted == result.stats.evaluations == 3
        @test result.stats.rejected == 0
        @test all(ismissing, (result.stats.exponentials, result.stats.scalar_solves, result.stats.solver_steps))
        empty!(visits)
        backward = propagate(switched, (b, a); steps=2, boundaries=partition)
        @test visits == [(b, middle), (middle, cut), (cut, a)]
        @test backward ≈ piecewise' atol=1e-12
        empty!(visits)
        adaptive = propagate(switched, (a, b); boundaries=(cut,), tol=1e-10, diagnostics=true)
        @test adaptive.gate ≈ piecewise atol=1e-12
        @test adaptive.stats.accepted == 2
        @test adaptive.stats.evaluations == length(visits) == 6
        @test propagate(fourth, (a, a), g) ≈ unit atol=1e-12
        empty!(visits)
        zero_width = propagate(switched, (a, a); diagnostics=true)
        @test visits == [(a, a)]
        @test zero_width.gate == unit
        @test zero_width.stats.evaluations == 1
        @test zero_width.stats.accepted == zero_width.stats.rejected == 0
    end

    @testset "Adaptive trial reuse and normalized discrepancy" begin
        trials = Tuple{Float64,Float64}[]
        biased(left, right) = exp((-im * ((right-left) + (right-left)^3)) * z)
        function tracked(left, right)
            push!(trials, (left, right))
            return biased(left, right)
        end
        coarse = biased(0, 1)
        refined = biased(1/2, 1) * biased(0, 1/2)
        discrepancy = norm(coarse - refined) / sqrt(2)
        loose = propagate(tracked, (0, 1); tol=0.9, diagnostics=true)
        @test loose.gate ≈ refined atol=1e-13
        @test loose.stats.accepted == 1
        @test loose.stats.rejected == 0
        @test loose.stats.evaluations == length(trials) == 3
        @test loose.stats.max_discrepancy ≈ discrepancy atol=1e-13

        empty!(trials)
        split = propagate(tracked, (0, 1); tol=0.21, diagnostics=true)
        @test split.stats.accepted == 2
        @test split.stats.rejected == 1
        @test split.stats.evaluations == length(trials) == 7
        @test allunique(trials)
        @test (0.0, 0.5) in trials && (0.5, 1.0) in trials
        @test split.stats.max_discrepancy ≈ discrepancy atol=1e-13
        @test split.gate ≈ exp((-im * (1 + 1/16)) * z) atol=1e-12

        loose = propagate(fourth, (a, b), g; tol=1e-3, diagnostics=true)
        tight = propagate(fourth, (a, b), g; tol=1e-6, diagnostics=true)
        @test norm(tight.gate - reference) < norm(loose.gate - reference) / 20
        @test tight.stats.rejected > loose.stats.rejected
        @test tight.stats.evaluations == 3 + 4 * tight.stats.rejected
        @test tight.stats.accepted == 1 + tight.stats.rejected
        @test tight.stats.exponentials == 2 * tight.stats.evaluations
        @test tight.stats.scalar_solves == tight.stats.solver_steps == 0
        @test tight.gate' * tight.gate ≈ unit atol=1e-12
    end

    @testset "Bounded failures" begin
        counted = Ref(0)
        function imperfect(left, right)
            counted[] += 1
            h = right - left
            return exp((-im * (h + h^3)) * z)
        end
        for invalid in ((;steps=0), (;steps=1.5), (;tol=-1), (;tol=NaN),
                        (;min_width=-1), (;max_steps=0), (;boundaries=(NaN,)))
            @test_throws ArgumentError propagate(imperfect, (0, 1); invalid...)
        end
        @test counted[] == 0
        @test_throws ArgumentError propagate(imperfect, (0, Inf))
        @test_throws ArgumentError propagate(imperfect, (0, 1); tol=1e-6, max_steps=2)
        @test counted[] <= 2
        @test_throws ArgumentError propagate(imperfect, (0, 1); tol=1e-6, min_width=0.3)
        @test_throws ArgumentError propagate(imperfect, (0, 1); steps=4, max_steps=3)
        @test_throws ArgumentError propagate((_, _) -> [NaN 0; 0 1], (0, 1))
        @test_throws DimensionMismatch propagate((l, _) -> l == 0 ? unit : Matrix(I, 3, 3),
                                                 (0, 1); steps=2)
    end

    if Base.get_extension(sqt, :SymbolicQuantumTheoryTsit5Ext) !== nothing
        @testset "Live scalar solver work" begin
            generator = (-im * amplitude / hbar) * integral(sin(angle(t)), t, (start, stop)) * q.Z
            step = compile(exp(generator), q, operators; free_parameters=(start, stop, amplitude),
                           integrator=(; abstol=1e-13, reltol=1e-12), storage=:dense)
            integral_reference = (cos(angle(a)) - cos(angle(b))) / ω
            expected = exp((-im * g * integral_reference / hbar) * z)
            fixed = propagate(step, (a, b), g; steps=3, diagnostics=true)
            @test fixed.gate ≈ expected atol=1e-10
            @test fixed.stats.exponentials == fixed.stats.scalar_solves == fixed.stats.evaluations == 3
            @test fixed.stats.solver_steps >= fixed.stats.scalar_solves
            refined = propagate(step, (a, b), g; tol=1e-8, diagnostics=true)
            @test refined.gate ≈ expected atol=1e-10
            @test refined.stats.accepted == 1 && refined.stats.rejected == 0
            @test refined.stats.exponentials == refined.stats.scalar_solves == refined.stats.evaluations == 3
            @test refined.stats.solver_steps >= refined.stats.scalar_solves
        end
    end

    qt_extension = Base.get_extension(sqt, :SymbolicQuantumTheoryQuantumToolboxExt)
    if qt_extension !== nothing
        @testset "QuantumToolbox output and composite dimensions" begin
            qt = qt_extension.QT
            spectator = HilbertSpace(:subdivision_spectator; dimension=3)
            native_operators = Dict(op => qt.Qobj(matrix) for (op, matrix) in operators)
            plan = compile(commutator_free(pulse; order=4), (q.space, spectator), native_operators;
                           free_parameters=(start, stop, amplitude), storage=:dense)
            native = propagate(plan, (a, b), g; steps=8, diagnostics=true)
            @test native.gate isa qt.QuantumObject
            @test native.gate.dims == ([2, 3], [2, 3])
            @test native.gate.data ≈ kron(propagate(fourth, (a, b), g; steps=8), Matrix(I, 3, 3)) atol=1e-12
            @test native.stats.exponentials == 16
            backward = propagate(plan, (b, a), g; steps=8)
            @test backward.data ≈ native.gate.data' atol=1e-12
        end
    end
end
