using Symbolics: @variables

@testset "Products of moving scalar integrals" begin
    sqt = SymbolicQuantumTheory
    @variables t s r b A ω
    q = HilbertSpace(:integral_product_qubit; dimension=2)
    X, Z = operator(:X, q), operator(:Z, q)
    xm, zm = [0 1; 1 0], [1 0; 0 -1]
    bindings = Dict(X => xm, Z => zm)
    a = 0.31
    first_history = integral(s - a, s, (a, t))
    second_history = integral((r - a)^2, r, (a, t))
    product = integral((t - a) * first_history * second_history, t, (a, b))
    switched = integral(second_history * first_history * (t - a), t, (a, b))
    scaled = integral(A * integral((t - a) * (s - a), s, (a, t)) * second_history, t, (a, b))
    square = integral(first_history * first_history, t, (a, b))

    extraction = sqt.integral_words(product * X + switched * Z + scaled * X + square * Z)
    @test length(extraction.words) == 2
    @test !sqt.contains_held_binding(extraction.expression)
    @test length(extraction.nodes) == 4
    square_node = extraction.nodes[extraction.words[2].root]
    @test length(square_node.children) == 2
    @test square_node.children[1] == square_node.children[2]

    @test_throws ArgumentError sqt.integral_words(product; max_terms=1)
    wrong_limit = integral(s, s, (a + 1, t))
    @test_throws ArgumentError sqt.integral_words(integral(first_history * wrong_limit, t, (a, b)))

    # This small direct graph exercises the product RHS without depending on a solver.
    identity_kernel(t, _) = 1
    linear_kernel(t, _) = t
    nodes = [sqt.ScalarIntegralNode(linear_kernel, ()),
             sqt.ScalarIntegralNode(identity_kernel, (1, 1))]
    options = sqt.integral_options((;))
    group = sqt.scalar_integral_group(nodes, (2,), options)
    rates = zeros(2)
    sqt.scalar_integral_rhs!(rates, [2.0, 0.0], group, zeros(2), 3.0, (), (0.0, 3.0))
    @test rates == [3.0, 4.0]

    if Base.get_extension(sqt, :SymbolicQuantumTheoryTsit5Ext) !== nothing
        integrator = (; abstol=1e-12, reltol=1e-10)
        expr = product * X + switched * Z + scaled * X + square * Z
        plan = compile(expr, q, bindings; free_parameters=[A, b], integrator)
        @test length(only(plan.integrals.intervals).group.states) == 4
        for hi in (-0.73, a, 1.97), amplitude in (-0.2, 1.3)
            width = hi - a
            mixed = width^7 / 42
            squared = width^5 / 20
            expected = (1 + amplitude) * mixed * xm + (mixed + squared) * zm
            @test plan(amplitude, hi) ≈ expected atol=2e-10
        end
        @test_throws ArgumentError compile(expr, q, bindings; integrator=(; maxstates=3))

        # Only the cosine is live, but its fixed polynomial sibling is needed
        # at every time in the live solve.
        phase_history = integral(cos(ω * (s - a)), s, (a, t))
        hi = 1.83
        fixed_end = integral(first_history * phase_history, t, (a, hi))
        mixed_plan = compile(fixed_end * X, q, bindings; integrator)
        @test length(only(mixed_plan.integrals.intervals).group.states) == 3
        for frequency in (0.8, 2.7)
            width = hi - a
            phase = frequency * width
            expected = (-width^2 * cos(phase) / frequency +
                        2width * sin(phase) / frequency^2 +
                        2(cos(phase) - 1) / frequency^3) / (2frequency)
            @test mixed_plan(frequency) ≈ expected * xm atol=2e-10
        end
    end
end
