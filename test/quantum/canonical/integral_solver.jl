using Test
using SymbolicQuantumTheory

@testset "Ordered scalar integral graph" begin
    sqt = SymbolicQuantumTheory
    options = sqt.integral_options((;))
    @test sqt.integral_options((; breakpoints=(1, -0.0, 0.0))).breakpoints === (0.0, 1.0)
    f(t, _) = t
    g(t, _) = t^2
    h(t, _) = sin(t)
    group = sqt.scalar_integral_group([(f, g), (h, g), (f, g), ()], options)
    @test length(group.states) == 3
    @test length(group.kernels) == 3
    @test group.terminals[1] == group.terminals[3]
    @test sqt.solve_integral_group(group, 2, 2, (), options) == [0, 0, 0, 1]
    @test_throws ArgumentError sqt.solve_integral_group(group, 0, Inf, (), options)
    @test_throws ArgumentError sqt.scalar_integral_group(
        [(f, g), (h, g)], sqt.integral_options((; maxstates=2)),
    )
    for invalid in ((; method=:other), (; abstol=0), (; reltol=Inf), (; maxsteps=0),
                    (; maxstates=1.5), (; breakpoints=(NaN,)), (; unknown=true))
        @test_throws ArgumentError sqt.integral_options(invalid)
    end

    if Base.get_extension(sqt, :SymbolicQuantumTheoryTsit5Ext) === nothing
        @test_throws ArgumentError sqt.solve_integral_group(group, 0, 1, (), options)
    else
        @test sqt.solve_integral_group(group, 0, 1, (), options)[[1, 3, 4]] ≈
              [1/15, 1/15, 1]
        @test sqt.solve_integral_group(group, 1, 0, (), options)[1] ≈ 1/10

        calls = Ref(0)
        counted(t, _) = (calls[] += 1; t)
        cubic(t, _) = t^3
        graph = sqt.scalar_integral_group([(counted, cubic), (cubic, counted)], options)
        samples = zeros(2)
        rates = zeros(4)
        sqt.scalar_integral_rhs!(rates, ones(4), graph, samples, 2.0, (), (0.0, 3.0))
        @test calls[] == 1
        @test rates == [8, 2, 2, 8]

        narrow(t, _) = 0.491 < t < 0.492 ? 1000.0 : 0.0
        constant_kernel(t, _) = 1.0
        split = sqt.integral_options((; breakpoints=[0.492, 0.491, 0.491, 100]))
        pulse = sqt.scalar_integral_group([(narrow,), (constant_kernel, narrow)], split)
        @test sqt.solve_integral_group(pulse, 0, 1, (), split) ≈ [1, 1 - 0.4915]
        @test sqt.solve_integral_group(pulse, 1, 0, (), split) ≈ [-1, 0.4915]
        @test only(sqt.solve_integral_group(
            sqt.scalar_integral_group([(narrow,)], split), 0.491, 0.492, (), split,
        )) ≈ 1
        @test_throws ArgumentError sqt.solve_integral_group(
            pulse, 0, 1, (), merge(split, (; maxsteps=1)),
        )

        ω = 83.2
        oscillation(t, _) = cos(ω*t + 0.7)
        oscillatory = sqt.scalar_integral_group([(oscillation,)], options)
        exact = (sin(ω + 0.7) - sin(0.7)) / ω
        loose = sqt.integral_options((; abstol=1e-6, reltol=1e-5))
        loose_value = only(sqt.solve_integral_group(oscillatory, 0, 1, (), loose))
        tight_value = only(sqt.solve_integral_group(oscillatory, 0, 1, (), options))
        @test abs(tight_value - exact) < 1e-9
        @test abs(tight_value - exact) < abs(loose_value - exact)

        invalid_kernel(t, _) = Inf
        invalid = sqt.scalar_integral_group([(invalid_kernel,)], options)
        @test_throws ArgumentError sqt.solve_integral_group(invalid, 0, 1, (), options)
    end
end
