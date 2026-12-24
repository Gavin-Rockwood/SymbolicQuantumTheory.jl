@testset "Sums over declared operator index domains" begin
    @variables L i j σ α
    @algebra IndexedSums begin
        @operator c(site ∈ 1:L, spin ∈ (-1, 1))
        @operator n(site ∈ 1:L)
        @operator spin_sector(spin ∈ (-1, 1))
        @operator other(site ∈ (0, 1))
        @operator position(site ∈ :sites)
        @operator momentum(mode ∈ :momenta)
        @operator D(site ∈ 1:L, α)
        @operator bare(α)
        @operator ray(site ∈ ℕ₀)
        @basis state(site ∈ 1:2) begin end
    end
    a = IndexedSums(:indexed_sum_domains)
    concrete = IndexedSums(:concrete_sum_domains; L=2)
    b = IndexedSums(:other_indexed_sum_domains; L=2)

    held = sum(a.c[i, σ], (i, σ))
    @test free_indices(held) == Set((L,))
    @test expand(held) === held
    @test occursin(raw"\{-1,1\}", repr(MIME"text/latex"(), held))
    finite = substitute(held, Dict(L => 2))
    @test isempty(free_indices(finite))
    @test expand(finite) == a.c(1, -1) + a.c(1, 1) + a.c(2, -1) + a.c(2, 1)
    @test_throws ArgumentError expand(finite; max_terms=3)

    @test expand(sum(concrete.c[i, σ] + concrete.n[i] * concrete.spin_sector[σ], (i, σ))) ==
          expand(sum(concrete.c[i, σ] + concrete.n[i] * concrete.spin_sector[σ], (i, σ), (1:2, (-1, 1))))
    @test expand(sum(concrete.c[i, σ] * concrete.n[j], (σ, j))) ==
          expand(sum(concrete.c[i, σ] * concrete.n[j], (σ, j), ((-1, 1), 1:2)))
    @test expand(sum(concrete.n[i] * concrete.state(i), i)) ==
          concrete.n(1) * concrete.state(1) + concrete.n(2) * concrete.state(2)
    @test_throws ArgumentError sum(concrete.n[i] + concrete.other[i], i)
    @test_throws ArgumentError sum(concrete.c[i, i], i)
    @test_throws ArgumentError sum(concrete.n[i] * b.n[j], (i, j))
    @test_throws ArgumentError sum(concrete.position[i] * concrete.momentum[i], i)
    @test expand(sum(concrete.n[i] + concrete.other[i], i, (1,))) ==
          concrete.n(1) + concrete.other(1)

    named = sum(concrete.position[i] * concrete.momentum[j], (i, j))
    @test isempty(free_indices(named))
    @test expand(named) === named
    @test occursin("sites", repr(MIME"text/latex"(), named))
    @test occursin("momenta", repr(MIME"text/latex"(), named))
    infinite = sum(concrete.ray[i], i)
    @test expand(infinite) === infinite

    @test_throws ArgumentError sum(concrete.D[i, α], α)
    @test_throws ArgumentError sum(concrete.bare(α), α)
    @test_throws ArgumentError sum(concrete.n[i + 1], i)
    @test expand(sum(concrete.bare(α), α, (2, 4))) == concrete.bare(2) + concrete.bare(4)
    @test free_indices(sum(concrete.D[i, α], i)) == Set((α,))
    @test_throws ArgumentError expand(sum(concrete.n[i], i, (3,)))
    @test_throws ArgumentError expand(substitute(sum(concrete.n[i] * concrete.n[j], i), Dict(j => 3)))

    callback = sum((:i, :σ), (1:2, k -> (k,))) do site, spin
        concrete.D(site, spin + α)
    end
    after = substitute(callback, Dict(α => i))
    @test free_indices(after) == Set((i,))
    @test expand(after) == concrete.D(1, 1 + i) + concrete.D(2, 2 + i)
    first = substitute(sum(concrete.D[i, α], i), Dict(α => i))
    @test free_indices(first) == Set((i,))
    @test expand(substitute(first, Dict(i => 2))) == concrete.D(1, 2) + concrete.D(2, 2)

    nested = sum(:i, (1, 2)) do outer
        expand(sum(concrete.D[i, outer + α], i))
    end
    @test free_indices(substitute(nested, Dict(α => i))) == Set((i,))
    @test expand(substitute(nested, Dict(α => i))) == expand(sum(
        concrete.D[j, i + σ], (σ, j), ((1, 2), (1, 2))))
end
