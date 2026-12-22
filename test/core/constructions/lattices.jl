using Test
using SymbolicQuantumTheory

@testset "Finite lattice geometry" begin
    chain = Lattice(4)
    @test length(chain) == 4
    @test sites(chain) == 1:4
    @test bonds(chain) == ((1, 2), (2, 3), (3, 4))
    @test bonds(Lattice(4; periodic=true)) == ((1, 2), (1, 4), (2, 3), (3, 4))
    @test isempty(bonds(Lattice(1; periodic=true)))
    @test bonds(Lattice(2; periodic=true)) == ((1, 2),)

    rectangle = Lattice((3, 2))
    @test length(rectangle) == 6
    @test bonds(rectangle) == ((1, 2), (1, 4), (2, 3), (2, 5),
                               (3, 6), (4, 5), (5, 6))
    @test bonds(Lattice((3, 2); periodic=true)) ==
          ((1, 2), (1, 3), (1, 4), (2, 3), (2, 5), (3, 6), (4, 5), (4, 6), (5, 6))
    cube = Lattice((2, 2, 2); periodic=true)
    @test length(cube) == 8
    @test length(bonds(cube)) == 12
    @test filter(edge -> first(edge) == 1, bonds(cube)) == ((1, 2), (1, 3), (1, 5))
    @test bonds(Lattice((1, 3); periodic=true)) == ((1, 2), (1, 3), (2, 3))

    explicit = Lattice(4, [(3, 4), (3, 2), (2, 1), (1, 2)])
    @test explicit == chain == Lattice((4,))
    @test isequal(explicit, chain)
    @test hash(explicit) == hash(chain)
    @test bonds(Lattice(4, [4 => 1, 3 => 1])) == ((1, 3), (1, 4))
    @test bonds(Lattice(4, [[4, 1], [3, 1]])) == ((1, 3), (1, 4))
    @test bonds(Lattice(4, ((2, 1), (1, 2), (3, 4)))) == ((1, 2), (3, 4))
    @test length(Lattice(5, [(1, 2)])) == 5

    @test isempty(sites(Lattice(0)))
    @test isempty(bonds(Lattice((2, 0, 3); periodic=true)))
    @test Lattice(0, ()) == Lattice(0)
    @test_throws ArgumentError Lattice(-1)
    @test_throws ArgumentError Lattice(true)
    @test_throws ArgumentError Lattice(())
    @test_throws ArgumentError Lattice((2, -1))
    @test_throws ArgumentError Lattice((2, 1.5))
    @test_throws ArgumentError Lattice((typemax(Int), 2))
    @test_throws ArgumentError Lattice(2, nothing)
    @test_throws ArgumentError Lattice(2, [(1,)])
    @test_throws ArgumentError Lattice(2, [(1, 1)])
    @test_throws ArgumentError Lattice(2, [(0, 1)])
    @test_throws ArgumentError Lattice(2, [(1, 3)])
    @test_throws ArgumentError Lattice(2, [(1, true)])
end
