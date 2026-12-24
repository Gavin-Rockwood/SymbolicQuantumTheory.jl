using Symbolics: @variables

@testset "Parameterizing complete operator products" begin
    @algebra RecipeMode begin
        @operator a
        @derived N = a' * a
        @commutators begin
            [a, a'] => 1
        end
        @order a' a
    end
    b, c = RecipeMode(:recipe_b), RecipeMode(:recipe_c)
    @variables ω α g EC EJ x y
    facts = Relations(positive=(EC, EJ))
    ν = sqrt(8EC * EJ) - EC
    K = b.a'^2 * b.a^2
    T, P = b.a' * c.a, b.a' * c.a'
    link = T + T' - P - P'

    @testset "Collect a signed qubit–coupler interaction" begin
        interaction = g * T + g * T' - g * P - g * P'
        @test collect_like_coefficients(interaction) == g * link
        @test expand(interaction; group_coefficients=true) == g * link
        @test expand(g * link) == interaction
    end

    @testset "Complete words, scope and exact weights" begin
        @test coefficient(2 * T + 3 * c.a * b.a', T) == 5
        @test coefficient(3 * c.N * T, T) == 0
        @test coefficient(3 * T * c.N, T) == 3  # [a, N] = a
        @test coefficient(3 * c.a * b.a' * c.N, T) == 3
        @test coefficient(3 * T, P) == 0
        @test coefficient(3 * T, 2 * T) === 3//2
        @test coefficient(3im * T, 2im * T) === 3//2
        @test coefficient(2 * b.a * b.a', b.N) == 2
        @test coefficient(2 * b.N, c.N) == 0
        @test coefficient(2 * b.N + 3 * c.N, b.N) == 2
        @test coefficient(3 * (b.N + c.N), b.N) == 3
        @test_throws ArgumentError coefficient(T, T + P)
        @test_throws ArgumentError coefficient(x * link, T; max_terms=2)
        @algebra AlternateRecipeMode b.space begin
            @operator a
        end
        @test coefficient(b.a, AlternateRecipeMode.a) == 0
        @test_throws ArgumentError parameterize(b.a, ω => AlternateRecipeMode.a)
    end

    @testset "Frequency, Kerr and signed coupling" begin
        H = ν * b.N - EC * (K / 2) + x * (T + b.a * c.a' - P - b.a * c.a)
        named, history = parameterize(H, ω => b.N, α => K / 2, g => link; relations=facts)
        @test named == ω * b.N + α * (K / 2) + g * link
        @test isequal(keys(history), [ω, α, g])
        @test isequal(history[ω], ν)
        @test isequal(history[α], -EC)
        @test isequal(history[g], x)
        restored = substitute(named, history)
        for body in (b.N, K, T, T', P, P')
            @test isequal(coefficient(restored, body; relations=facts),
                          coefficient(H, body; relations=facts))
        end
    end

    @testset "Unselected summands and naming conflicts" begin
        H = x * b.N + x * c.N + x * b.N * c.N
        named, history = parameterize(H, ω => b.N)
        @test named == ω * b.N + x * c.N + x * b.N * c.N
        @test substitute(named, history) == H
        repeated, history = parameterize(x * b.N + y * b.N, ω => b.N)
        @test repeated == ω * b.N
        @test isequal(history[ω], x + y)
        @test_throws ArgumentError parameterize(H, x => b.N)
        @test_throws ArgumentError parameterize(H + im * ω * T, ω => b.N)
        @test_throws ArgumentError parameterize(y * b.N, ω => b.N;
            relations=Relations(equations=(Equation(y, ω),)))
        @test_throws ArgumentError parameterize(im * T, g => T)
        phased, history = parameterize(3im * (T - T'), g => im * (T - T'); max_terms=10)
        @test isequal(history[g], 3)
        @test only(history.steps).kwargs.max_terms == 10
        @test_throws ArgumentError parameterize(H, x + y => b.N)
        @test_throws ArgumentError parameterize(H, ω => b.N, ω => c.N)
        @test_throws ArgumentError parameterize(H, ω => b.N, α => b.N)
        @test_throws ArgumentError parameterize(H, ω => b.N, α => ω * c.N)
        @test_throws ArgumentError parameterize(H, g => T)
        @test_throws ArgumentError parameterize(x * T - x * T + y * P, g => T + P)
        @test_throws ArgumentError parameterize(x * T, g => T - T)
        @test_throws ArgumentError parameterize(x * T + y * T', g => T + T')
        @test_throws ArgumentError parameterize(x * (T + T' + P + P'), g => link)
    end
end
