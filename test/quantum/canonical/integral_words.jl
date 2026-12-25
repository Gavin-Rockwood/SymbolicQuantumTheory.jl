using Symbolics: @variables, build_function

@testset "Recovering scalar ordered words" begin
    namespace = SymbolicQuantumTheory
    @variables t s A ω β
    space = HilbertSpace(:ordered_word_qubit; dimension=2)
    D, X = operator(:D, space), operator(:X, space)

    @testset "Lexical scopes and equal words" begin
        a, b = -0.2, 1.1
        first_word(f, outer, inner) =
            integral(f(outer) * integral(sin(inner), inner, (a, outer)), outer, (a, b))
        lhs = first_word(cos, t, s)
        renamed = first_word(cos, s, t)
        other = first_word(exp, t, s)
        extraction = namespace.integral_words(lhs * D + (A * renamed + other) * X)
        @test length(extraction.words) == 2
        @test extraction.words[1].kernels == (cos(extraction.time), sin(extraction.time))
        @test extraction.words[2].kernels == (exp(extraction.time), sin(extraction.time))
        @test all(w -> w.lower == a && w.upper == b, extraction.words)
        @test !namespace.contains_held_binding(extraction.expression)

        reversed = integral(cos(t) * integral(sin(s), s, (b, t)), t, (b, a))
        different = namespace.integral_words(lhs + reversed)
        @test Set((w.lower, w.upper) for w in different.words) == Set(((a, b), (b, a)))

        # An inner dummy and its outer endpoint can have the same written name.
        shadowed = namespace.integral_words(integral(integral(t, t, (0, t)), t, (0, β)))
        @test only(shadowed.words).kernels == (1, shadowed.time)
        @test isequal(only(shadowed.words).upper, β)

        independent = integral(integral(A * t * s, s, (1, 2)), t, (0, 3))
        separated = namespace.integral_words(independent)
        @test [(w.lower, w.upper, w.kernels) for w in separated.words] ==
              [(1, 2, (separated.time,)), (0, 3, (separated.time,))]
        @test isequal(simplify(substitute(separated.expression,
                     Dict(A => 2, separated.words[1].slot => 3 // 2,
                          separated.words[2].slot => 9 // 2))), 27 // 2)

        imaginary = namespace.integral_words(integral(im * sin(t), t, (0, 1)); max_terms=1)
        @test only(imaginary.words).kernels == (sin(imaginary.time),)
        @test isequal(simplify(substitute(imaginary.expression,
                     Dict(only(imaginary.words).slot => 2))), 2im)
    end

    @testset "Unsupported integrands" begin
        @test_throws ArgumentError namespace.integral_words(integral(integral(exp(t * s), s, (0, t)), t, (0, 1)))
        @test_throws ArgumentError namespace.integral_words(integral(integral(sin(s), s, (1, t)), t, (0, 1)))
        @test_throws ArgumentError namespace.integral_words(integral(integral(sin(s), s, (0, 2t)), t, (0, 1)))
        @test_throws ArgumentError namespace.integral_words(integral(prod(t * D, t, 1:2), s, (0, 1)))
        @test_throws ArgumentError namespace.integral_words(integral(guarded_divide(t, A), t, (0, 0)))
        @test_throws ArgumentError namespace.integral_words(integral(A * sin(t) + β * cos(t), t, (0, 1)); max_terms=1)
    end

    @testset "Two-moment oracle" begin
        dm = [1 0; 0 -1]
        xm = [0 1; 1 0]
        bindings = Dict(D => dm, X => xm)
        a, b = 0.37, 1.83
        midpoint = (a + b) / 2
        σ = (b - a) / 4
        frequency, phase = 2π * 2.13, 0.42
        envelope(x) = exp(-((x - midpoint) / σ)^2 / 2) - exp(-2)
        waveform(x) = envelope(x) * cos(frequency * x + phase)

        function simpson(f, lo, hi; panels=96)
            step = (hi - lo) / panels
            return step / 3 * (f(lo) + f(hi) + sum(
                (isodd(i) ? 4 : 2) * f(lo + i * step) for i in 1:panels-1))
        end

        function recovered_matrix(expression, amplitude)
            extracted = namespace.integral_words(expression)
            @test !namespace.contains_held_binding(extracted.expression)
            @test all(w -> w.slot isa Real && all(k -> k isa Real, w.kernels), extracted.words)
            @test all(extracted.words) do word
                all(kernel -> !namespace.binding_occurs(A, kernel), word.kernels)
            end
            slots = Dict{Any,Any}()
            namespace.binding_occurs(A, extracted.expression) && (slots[A] = amplitude)
            for word in extracted.words
                kernels = map(word.kernels) do kernel
                    namespace.binding_occurs(extracted.time, kernel) || return _ -> kernel
                    return build_function(kernel, extracted.time; expression=Val(false))
                end
                function solve(kernels, upper)
                    isempty(kernels) && return 1
                    return simpson(x -> first(kernels)(x) * solve(Base.tail(kernels), x), word.lower, upper)
                end
                slots[word.slot] = solve(kernels, word.upper)
            end
            return compile(extracted.expression, space, bindings; parameters=slots, storage=:dense)()
        end

        amplitude = 0.31
        for (lo, hi) in ((a, b), (b, a))
            polynomial = propagator(D + t * X, (lo, hi); time=t, hbar=1)
            polynomial_expected = -im * ((hi - lo) * dm + (hi^2 - lo^2) / 2 * xm) +
                                  (hi - lo)^3 / 12 * (dm * xm - xm * dm)
            @test recovered_matrix(magnus(polynomial; generator=true), amplitude) ≈ polynomial_expected atol=1e-12

            U = propagator(D + A * waveform(t) * X, (lo, hi); time=t, hbar=1)
            Ω = magnus(U; order=2, generator=true)
            expected = -im * (hi - lo) * dm - im * amplitude * simpson(waveform, lo, hi) * xm +
                       amplitude * simpson(x -> (x - midpoint) * waveform(x), lo, hi) * (dm * xm - xm * dm)
            @test recovered_matrix(Ω, amplitude) ≈ expected atol=1e-7
            @test recovered_matrix(exp(evaluate_integrals(Ω)), amplitude) ≈ exp(expected) atol=1e-7
            @test recovered_matrix(Ω', amplitude) ≈ expected' atol=1e-7

            dyson_series = dyson(U; order=2)
            @test recovered_matrix(dyson_series, amplitude) ≈
                  recovered_matrix(evaluate_integrals(dyson_series), amplitude) atol=1e-7
        end
    end
end
