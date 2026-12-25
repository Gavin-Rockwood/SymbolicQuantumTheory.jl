using SymbolicQuantumTheory: PerturbationScalars, perturbation_classify, perturbation_divide,
    perturbation_fingerprint, perturbation_gap, perturbation_iszero, perturbation_require_exact,
    perturbation_same_up_to_sign, perturbation_scalar, perturbation_tidy
using SpecialFunctions: besselj, erf
using Symbolics: @variables, Symbolics

@testset "Solve-local zero verdicts" begin
    @variables x y z w a b n::Integer f(..)
    s = PerturbationScalars(Relations())
    zero_of(value) = perturbation_iszero(s, value)
    positive = PerturbationScalars(Relations(positive=(x,)))

    @testset "Nonzero, tiny and cancelling values" begin
        @test !zero_of(x) && !zero_of(x - y) && !zero_of(f(x) - f(y))
        @test !zero_of(x * (1 // big(10)^80))
        big80 = Symbolics.Num(big(10)^80)
        @test zero_of((x + big80) - big80 - x)
        @test zero_of((x + 1) * (x - 1) - x^2 + 1)
        big30 = Symbolics.Num(big(10)^30)
        @test !zero_of((x + big30)^2 - big30^2)
        # The remainder is below 256 bits of the cancelled terms.
        big80b = Symbolics.Num(big(10)^80)
        @test !zero_of((x + big80b)^2 - big80b^2)
        @test zero_of((x + y) / (x + y) - 1)
        @test zero_of(x / 3 + x / 3 + x / 3 - x)
        third = Symbolics.Num(1 // 3)
        @test zero_of((x + third)^2 - x^2 - 2x / 3 - 1 // 9)
        @test !zero_of((x + third)^2 - x^2 - 2x / 3 - 1 // 8)
    end

    @testset "Literals and constants" begin
        @test zero_of(0) && !zero_of(1 // 3) && zero_of(Symbolics.Num(0))
        @test perturbation_scalar(s, Symbolics.Num(3)) === 3
        @test perturbation_scalar(s, 4 // 2) === 2
        @test perturbation_scalar(s, complex(2, 0)) === 2
        r2, r3, r6 = sqrt.(Symbolics.Num.((2, 3, 6)))
        @test zero_of(r2 * r3 - r6)
        @test perturbation_scalar(s, r2 * r3 - r6) === 0
        @test !zero_of(r2 + r3 - r6)
        @test zero_of(sqrt(r2 * r3) - sqrt(r6))
        @test zero_of(Symbolics.Num(π) * x - x * Symbolics.Num(π))
        @test !zero_of(Symbolics.Num(π) - 22 // 7)
    end

    @testset "Domains and positivity" begin
        @test !zero_of(x - sqrt(x^2))
        @test perturbation_iszero(positive, x - sqrt(x^2))
        @test !zero_of(x * y - sqrt(x^2 * y^2))
        @test zero_of(sqrt(x^2)^2 - x^2)
        @test zero_of(sqrt(n - 1)^2 - (n - 1))
        @test !zero_of(sqrt(n - 1) - sqrt(n))
        @test zero_of((-1)^n * (-1)^n - 1)
        @test !zero_of((-1)^n - 1) && !zero_of((-1)^n + 1)
        @test zero_of((-1)^(n * (n + 1)) - 1)
        @test !zero_of(sqrt(-x)) && !zero_of(sqrt(x - 10^7))
        # A radicand that cancels within rounding counts as zero.
        @test zero_of(sqrt((x + 1)^2 - x^2 - 2x - 1))
        @test zero_of(exp(x) * exp(y) - exp(x + y))
        @test zero_of(sin(x)^2 + cos(x)^2 - 1)
        @test zero_of(abs(x)^2 - x^2) && !zero_of(abs(x) - x)
    end

    @testset "Complex coefficients" begin
        @test !zero_of(im * x) && zero_of(complex((x + 1)^2 - x^2 - 2x - 1, Symbolics.Num(0)))
        @test perturbation_scalar(s, complex(x, Symbolics.Num(0))) === x
        value = perturbation_scalar(s, complex((x + 1)^2 - x^2 - 2x - 1, y))
        @test value isa Complex && real(value) === Symbolics.Num(0) && isequal(imag(value), y)
    end

    @testset "Results stay unsimplified and unconfirmed zeros are recorded" begin
        t = PerturbationScalars(Relations())
        raw = (x + 1)^2 - x^2
        @test perturbation_scalar(t, raw) === raw
        @test perturbation_scalar(t, (x + 1)^2 - x^2 - 2x - 1) === 0
        @test isempty(t.unconfirmed)
        large = sum((x + k)^2 - x^2 - 2k * x - k^2 for k in 1:60)
        @test perturbation_scalar(t, large) === 0
        @test perturbation_iszero(t, large)
        @test length(t.unconfirmed) == 1 && isequal(only(t.unconfirmed), large)
    end

    @testset "Unsupported functions use exact reduction" begin
        @test !zero_of(erf(x)) && !zero_of(besselj(0, x) - besselj(1, x))
        @test zero_of(erf(x) * (x + 1) - x * erf(x) - erf(x))
        @variables u::Complex
        @test !zero_of(real(u))
    end

    @testset "Floats are rejected everywhere" begin
        half = Symbolics.Num(0.5)
        floats = (0.25, half, 0.25x, x + 0.25, x^0.5, x^2.0, sqrt(0.5x), exp(1 + 0.5x),
                  f(0.5x), erf(0.5x), complex(0.5, 1.0), complex(x, 0.5y), big"0.5")
        for value in floats
            @test_throws ArgumentError perturbation_require_exact(s, value, "H0")
            @test_throws ArgumentError perturbation_scalar(s, value)
        end
        err = try perturbation_require_exact(s, x + 0.25, "H0") catch e; e end
        @test occursin("floating-point value 0.25 in H0", err.msg)
        for value in (im, π, 1 // 3, x, complex(x, y), π * x, x^(1 // 2), big(10)^30)
            @test perturbation_require_exact(s, value, "H0") === nothing
        end
        for value in (Inf, NaN, 1 // 0, complex(1 // 0, 0 // 1))
            err = try perturbation_scalar(s, value) catch e; e end
            @test err isa ArgumentError && occursin("finite", err.msg)
        end
    end

    @testset "Gaps, assumptions and equations" begin
        @test perturbation_classify(s, x - x) === :zero
        @test perturbation_classify(s, 2) === :nonzero
        @test perturbation_classify(s, sqrt(Symbolics.Num(2)) - 1) === :nonzero
        @test perturbation_classify(s, x) === :unknown
        @test perturbation_classify(s, x - y) === :unknown
        @test perturbation_classify(s, x - sqrt(x^2)) === :unknown
        @test perturbation_classify(positive, x - sqrt(x^2)) === :zero
        @test perturbation_classify(positive, x) === :nonzero
        @test perturbation_classify(s, complex(x, Symbolics.Num(1))) === :nonzero
        @test perturbation_classify(s, complex(x - x, x - x)) === :zero
        @test perturbation_classify(s, complex(x, y)) === :unknown
        @test_throws ArgumentError perturbation_divide(s, y, x - x)
        @test perturbation_divide(s, 1, 3) == 1 // 3
        @test perturbation_divide(s, 3, complex(1, 1)) == complex(3 // 2, -3 // 2)
        @test perturbation_iszero(s, perturbation_divide(s, y, Symbolics.Num(π)) * π - y)

        facts = PerturbationScalars(extend(Relations(), Assumption(2a, Nonzero())))
        @test perturbation_classify(facts, 2a) === :nonzero
        @test perturbation_classify(facts, -2a) === :nonzero
        @test isequal(perturbation_divide(facts, 1, 2a), 1 / (2a))
        large = sum((a + k)^2 for k in 1:80)
        flipped = PerturbationScalars(extend(Relations(), Assumption(-large, Nonzero())))
        @test perturbation_classify(flipped, large) === :nonzero

        resonant = PerturbationScalars(extend(Relations(), Equation(a, zero(a))))
        @test perturbation_classify(resonant, a) === :zero
        @test iszero(perturbation_gap(resonant, a))
        @test_throws ArgumentError perturbation_divide(resonant, 1, a)
        tied = PerturbationScalars(extend(Relations(), Equation(a, b + 1)))
        @test isequal(perturbation_divide(tied, 1, a), 1 / (b + 1))
    end

    @testset "Fingerprints, signs and determinism" begin
        @test perturbation_same_up_to_sign(s, x - y, y - x)
        @test perturbation_same_up_to_sign(s, x - y, x - y)
        @test !perturbation_same_up_to_sign(s, x - y, x + y)
        @test perturbation_same_up_to_sign(s, complex(x, y), complex(-x, -y))
        @test perturbation_fingerprint(s, -3) === 3.0
        @test perturbation_fingerprint(s, erf(x)) === nothing
        @test perturbation_fingerprint(s, sqrt(x - 10^7)) === nothing
        state() = (t = current_task(); (t.rngState0, t.rngState1, t.rngState2, t.rngState3))
        before = state()
        values = (x, x - y, f(x) * w + z, sqrt(n + 1), complex(x, y))
        first_run = PerturbationScalars(Relations())
        second_run = PerturbationScalars(Relations())
        prints = [perturbation_fingerprint(first_run, v) for v in values]
        @test all(p -> p isa Float64 && p > 0, prints)
        @test prints == [perturbation_fingerprint(second_run, v) for v in reverse(values)] |> reverse
        @test state() == before
    end

    @testset "Output tidying" begin
        @test isequal(perturbation_tidy(s, (x + 1)^2 - x^2 - 1), 2x)
        @test perturbation_tidy(s, complex((x + 1)^2 - x^2 - 2x, x - x)) === 1
        large = sum((x + k)^2 for k in 1:80)
        @test perturbation_tidy(s, large) === large
        # Expanding this wraps 2^32 * 2^32 to zero in machine integers.
        wraps = (2^32 * x + 1) * (2^32 * y + 1)
        @test perturbation_tidy(s, wraps) === wraps
        @test !zero_of(wraps - 2^32 * x - 2^32 * y - 1)
        @test perturbation_classify(s, wraps - 2^32 * x - 2^32 * y - 1) === :unknown
    end
end
