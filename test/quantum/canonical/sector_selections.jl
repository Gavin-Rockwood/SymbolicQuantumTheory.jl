using Symbolics: @variables

@testset "Occupation sector selections" begin
    b = BosonModes(:sector_bosons, 2)
    two = sector(b, 2)
    @test length(two) == 3
    @test occupation_labels(two) == [(2, 0), (1, 1), (0, 2)]
    cutoff = sector(b, 0:2)
    @test length(cutoff) == 6
    @test occupation_labels(cutoff) == [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    @test occupation_labels(sector(b, 2:3)) ==
          [(2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]
    @test occupation_labels(sector(b, 0:1:2)) == occupation_labels(cutoff)
    @test sprint(show, MIME"text/plain"(), cutoff) == "sector(sector_bosons, 0:2)"

    f = FermionModes(:sector_fermions, 4)
    @test length(sector(f, 2)) == 6
    @test occupation_labels(sector(f, 2)) ==
          [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (0, 1, 0, 1), (0, 0, 1, 1)]
    @test length(sector(f, 2:7)) == 11
    empty = sector(f, 7)
    @test iszero(length(empty))
    @test isempty(occupation_labels(empty))
    @test size(operator_matrix(f.c[1], empty, sector(f, 0))) == (0, 1)
    @test size(operator_matrix(f.c[1], sector(f, 0), empty)) == (1, 0)

    capped = multiparticle(0, 3; max_occupation=2)
    @test length(sector(capped, 3)) == 7
    @test occupation_labels(sector(capped, 3)) ==
          [(2, 1, 0), (2, 0, 1), (1, 2, 0), (1, 1, 1), (1, 0, 2), (0, 2, 1), (0, 1, 2)]
    @test occupation_labels(sector(capped, 5:7)) == [(2, 2, 1), (2, 1, 2), (1, 2, 2), (2, 2, 2)]

    @variables L
    for formal in (BosonModes(:formal_sector), FermionModes(:symbolic_sector, L))
        vacuum = sector(formal, 0)
        @test length(vacuum) == 1
        @test occupation_labels(vacuum) == [()]
        @test operator_matrix(formal.N[1], vacuum) == zeros(Int, 1, 1)
        @test_throws ArgumentError length(sector(formal, 1))
        @test_throws ArgumentError occupation_labels(sector(formal, 0:2))
    end
    zero_cap = multiparticle(0; max_occupation=0)
    @test occupation_labels(sector(zero_cap, 0:10)) == [()]
    @test length(sector(zero_cap, 1:10)) == 0

    @test_throws ArgumentError sector(b, -1)
    @test_throws ArgumentError sector(b, -1:2)
    @test_throws ArgumentError sector(b, true)
    @test_throws ArgumentError sector(b, 1//2)
    @test_throws ArgumentError sector(b, 2:1)
    @test_throws ArgumentError sector(b, 0:2:4)
    @test_throws ArgumentError sector(b, 2:-1:0)
    @test_throws ArgumentError sector(QAlgebra(b.space), 0)
    @test_throws ArgumentError operator_matrix(b.N[1], two; labels=[(2, 0)])
    @test_throws ArgumentError operator_matrix(b.N[1], two; rows=[(2, 0)])
    @test_throws ArgumentError operator_matrix(b.N[1], b.fock, two; rows=[(2, 0)], cols=[(2, 0)])
    @test_throws DimensionMismatch operator_matrix(b.N[1], empty)

    large = BosonModes(:large_sector, 100)
    @test length(sector(large, 2)) == 5050
    @test_throws OverflowError length(sector(large, typemax(Int)))
    @test_throws OverflowError length(sector(FermionModes(:large_fermi_sector, 200), 100))
    @test_throws OverflowError length(sector(b, 0:typemax(Int)))
end
