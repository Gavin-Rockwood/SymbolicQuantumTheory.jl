using LinearAlgebra: Diagonal
using Symbolics: @variables
import SymbolicQuantumTheory as SQT

@testset "Finite scalar harmonics" begin
    @variables t ω
    spectrum(value) = SQT.scalar_harmonics(value, t)
    @test spectrum(cos(3t)) == Dict(-3 => 1//2, 3 => 1//2)
    @test spectrum(sin(3t)) == Dict(-3 => -im/2, 3 => im/2)
    @test spectrum(exp(-3im*t)) == Dict(3 => 1)
    @test isequal(spectrum(exp(-im*ω*t)), Dict(ω => 1))
    @test isequal(spectrum(cos(ω*t)^2), Dict(-2ω => 1//4, 0 => 1//2, 2ω => 1//4))
    phase = spectrum(cos(3t + 1))
    @test phase[3] ≈ exp(-im)/2
    @test phase[-3] ≈ exp(im)/2
    denominator = ω - 2
    facts = extend(Relations(), Assumption(-denominator, Nonzero()))
    @test_throws ArgumentError spectrum(cos(t)/denominator)
    quotient = SQT.scalar_harmonics(cos(t)/denominator, t; relations=facts)
    @test all(value -> iszero(SQT.transition_scalar(2 * denominator * value - 1, facts)),
              values(quotient))
    @test_throws ArgumentError spectrum(sin(t^2))
    @test_throws ArgumentError spectrum(exp(t))
    @test_throws ArgumentError SQT.scalar_harmonics(cos(t)^9, t; max_terms=4)
end

@testset "Exact rotating frame and RWA" begin
    @algebra RWAQubit HilbertSpace(:rwa_qubit; dimension=2) begin
        @hermitian N
        @operator raise lower
        @adjoints raise => lower
        @commutators begin
            [N, raise] => raise
            [N, lower] => -lower
        end
        @basis level(n ∈ 0:1) begin
            @eigen N => n
            @action raise => (1-n) * level(1-n)
            @action lower => n * level(1-n)
        end
    end
    (; N, raise, lower, level) = RWAQubit
    @variables t w
    H = 5N + 2cos(3t) * (raise + lower)
    rotated = rotating_frame(H, 3N; time=t)
    separated = rwa(rotated; time=t, report=true)
    spectrum(A) = SQT.frame_harmonics(A, t)
    components = spectrum(rotated)
    @test Set(keys(components)) == Set((-6, 0, 6))
    @test operator_matrix(components[0], level) == [0 1; 1 2]
    @test operator_matrix(components[-6], level) == [0 0; 1 0]
    @test operator_matrix(components[6], level) == [0 1; 0 0]

    evaluate(A, at) = sum(exp(-im * frequency * at) * operator_matrix(coefficient, level)
                          for (frequency, coefficient) in spectrum(A))
    for at in (0.0, 0.32, 0.67)
        U = Diagonal([1, exp(3im * at)])
        bare = [0 2cos(3at); 2cos(3at) 5]
        direct = U * bare * U' - Diagonal([0, 3])
        @test evaluate(rotated, at) ≈ direct
        @test evaluate(separated.kept, at) + evaluate(separated.dropped, at) ≈ direct
    end
    @test Set(keys(spectrum(rwa(rotated; time=t, cutoff=6)))) == Set((-6, 0, 6))
    @test Set(keys(spectrum(rwa(rotated; time=t, cutoff=5)))) == Set((0,))
    @test domain(rwa(separated.dropped; time=t)) == domain(separated.dropped)
    @test operator_matrix(rwa(separated.dropped; time=t), level) == zeros(2, 2)

    symbolic = rotating_frame(5N + 2cos(w*t) * (raise + lower), w*N; time=t)
    @test_throws ArgumentError rwa(symbolic; time=t)
    @test_throws ArgumentError rwa(symbolic; time=t, cutoff=1)
    nonzero = extend(Relations(), Assumption(w, Nonzero()))
    @test Set(keys(spectrum(rwa(symbolic; time=t, relations=nonzero)))) == Set((0,))
    @test Set(keys(spectrum(rwa(symbolic; time=t, fast_frequencies=(2w,))))) == Set((0,))
    @test_throws ArgumentError rotating_frame(H, raise; time=t)
    @test_throws ArgumentError rotating_frame(H, t*N; time=t)

    second = RWAQubit(:rwa_spectator)
    independent = rotating_frame(H + second.N, 3N; time=t)
    @test domain(independent) == domain(H + second.N)
    @test operator_matrix(rwa(independent; time=t), (level, second.level)) ==
          operator_matrix(2N + raise + lower + second.N, (level, second.level))
end
