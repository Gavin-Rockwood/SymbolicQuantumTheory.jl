using Symbolics: @variables

@testset "Indexed bracket on declared operator domains" begin
    L = 2
    @algebra DomainFermion begin
        @operator c(i ∈ 1:L, σ ∈ (-1, 1))
        @commutators begin
            anticommutator(c(i, σ), c(j, τ)') => delta(i, j) * delta(σ, τ)
        end
    end

    modes = DomainFermion(:indexed_domain_fermions)
    unit = operator(identitymap(modes.space))
    zero_op = QExpr(zero(Operators(modes.space)))
    @test simplify(anticommutator(modes.c[1, -1], modes.c[1, -1]')) == unit
    @test simplify(anticommutator(modes.c[1, -1], modes.c[1, 1]')) == zero_op
    @test_throws ArgumentError modes.c[1, 0]

    @variables i j σ τ
    bracket = anticommutator(modes.c[i, σ], modes.c[j, τ]')
    @test simplify(bracket) == delta(i, j) * delta(σ, τ) * unit

    extended = DomainFermion(modes.space; L=3)
    @test simplify(anticommutator(extended.c[3, 1], extended.c[3, 1]')) == unit
    @test_throws ArgumentError modes.c[3, 1]
end

@testset "Declared operator index domains" begin
    L = 4
    labels = 2:2:6
    @algebra IndexedOperators begin
        @operator c(i ∈ 1:L, σ in (-1, 1))
        @operator mixed(i ∈ :sites, α)
        @operator D(α)
        @operator J(m ∈ HalfIntegers(-1))
        @operator ladder(k ∈ ℕ₀)
        @operator translate(k ∈ ℤ)
        @operator rational(k ∈ -1//2:1//2:1//2)
        @operator sample(k ∈ (0.25, 0.5))
        @operator captured(k ∈ labels)
    end

    indexed = IndexedOperators(:annotated_operators)
    @test indexed.c[2, -1] == indexed.c(2, -1)
    @test indexed.c[4, 1] == indexed.c(4, 1)
    @test_throws ArgumentError indexed.c[5, 1]
    @test_throws ArgumentError indexed.c[2, 0]
    @test_throws ArgumentError indexed.c[true, 1]
    @test_throws ArgumentError indexed.c[1]
    @test_throws ArgumentError indexed.c[1, 1, 1]
    @test indexed.mixed[100, im] == indexed.mixed(100, im)
    @test_throws ArgumentError indexed.mixed[im, 1]
    @test indexed.D(im) isa QExpr
    @test_throws MethodError indexed.D[1]
    @test indexed.J[-1//2] == indexed.J(-1//2)
    @test_throws ArgumentError indexed.J[1//3]
    @test_throws ArgumentError indexed.J[-3//2]
    @test indexed.ladder[0] == indexed.ladder(0)
    @test_throws ArgumentError indexed.ladder[-1]
    @test indexed.translate[-2] == indexed.translate(-2)
    @test_throws ArgumentError indexed.translate[1//2]
    @test indexed.rational[-1//2] == indexed.rational(-1//2)
    @test_throws ArgumentError indexed.rational[1//4]
    @test indexed.sample[0.25] == indexed.sample(0.25)
    @test_throws ArgumentError indexed.sample[0.75]
    @test indexed.captured[6] == indexed.captured(6)
    @test_throws ArgumentError indexed.captured[5]

    longer = IndexedOperators(indexed.space; L=6)
    @test longer.c[5, 1] == longer.c(5, 1)
    @test_throws ArgumentError indexed.c[5, 1]

    @variables i σ K
    symbolic = IndexedOperators(:symbolic_annotated_operators; L=K)
    @test symbolic.c[i, σ] == symbolic.c(i, σ)
    @test_throws ArgumentError symbolic.c[K + 1, 1]
    @test_throws ArgumentError symbolic.c[0, 1]
    @test indexed.mixed[i, im] == indexed.mixed(i, im)
    @test occursin("i ∈ 1:4", sprint(show, MIME"text/plain"(), indexed))
    @test occursin("i ∈ sites", sprint(show, MIME"text/plain"(), indexed))
end

@testset "Invalid operator index domains" begin
    for domain in (:((true, false)), :((0, 0)), :((0.0, -0.0)), :((1, Inf)),
                   :(1:0:3), :(false:true), :(nothing), :(HalfIntegers(Inf)))
        definition = :(@algebra InvalidOperatorDomain begin
            @operator A(i ∈ $domain)
        end)
        @test_throws ArgumentError eval(definition)
    end
end
