using Test
import Symbolics
using Symbolics: @variables

@testset "Embedded lattice links" begin
    chain = Lattice(3)
    coordinates = [[0//1], [1//2], [1//1]]
    embedded = LatticeGeometry(chain, coordinates)
    open_links = links(embedded)
    @test sites(embedded) == sites(chain)
    @test bonds(embedded) == bonds(chain)
    @test [(link.source, link.target) for link in open_links] == [(1, 2), (2, 3)]
    @test displacement(embedded, first(open_links)) === (1//2,)
    @test displacement(embedded, reverse(first(open_links))) === (-1//2,)
    @test bond_length(embedded, first(open_links)) == 1//2
    coordinates[2][1] = 4
    @test embedded[2] === (1//2,)
    @test displacement(embedded, first(open_links)) === (1//2,)

    @variables lattice_spacing
    symbolic = LatticeGeometry(chain, [0, lattice_spacing, 2lattice_spacing])
    @test isequal(only(displacement(symbolic, first(links(symbolic)))), lattice_spacing)
    symbolic_plane = LatticeGeometry(Lattice(2), [(0, 0), (lattice_spacing, 4)])
    symbolic_length = bond_length(symbolic_plane, only(links(symbolic_plane)))
    @test numerical(Symbolics.substitute(symbolic_length, Dict(lattice_spacing => 3))) == 5

    ring = Lattice(2; periodic=true)
    direct = LatticeLink(1, 2, (0,))
    image = LatticeLink(1, 2, (-1,))
    wrapped = LatticeGeometry(ring, [0, 1]; periods=(2,), links=(direct, image))
    @test bonds(ring) == ((1, 2),)
    @test links(wrapped) == (direct, image)
    @test direct != image
    @test reverse(reverse(image)) == image
    @test [displacement(wrapped, link) for link in links(wrapped)] == [(1,), (-1,)]
    @test [displacement(wrapped, reverse(link)) for link in links(wrapped)] == [(-1,), (1,)]
    @test all(link -> bond_length(wrapped, link) == 1, links(wrapped))

    diagonal_image = LatticeLink(1, 2, (1, 1))
    plane = LatticeGeometry(ring, ((0, 0), (1, 1));
                            periods=((2, 0), (0, 3)), links=(diagonal_image,))
    @test displacement(plane, diagonal_image) == (3, 4)
    @test bond_length(plane, diagonal_image) == 5
    adjacent = LatticeGeometry(ring, ((0, 0), (1, 1)))
    diagonal_length = bond_length(adjacent, only(links(adjacent)))
    @test !(diagonal_length isa AbstractFloat)
    @test numerical(diagonal_length) ≈ sqrt(2)

    @test_throws ArgumentError LatticeGeometry(chain, [0, 1])
    @test_throws ArgumentError LatticeGeometry(chain, [0, Inf, 2])
    @test_throws ArgumentError LatticeGeometry(chain, [0, 1, 2]; links=((1, 3, ()),))
    @test_throws ArgumentError LatticeGeometry(chain, [0, 1, 2]; links=((1, 2, ()),))
    @test_throws ArgumentError LatticeGeometry(ring, [0, 1]; periods=(2,))
    @test_throws ArgumentError LatticeGeometry(ring, [0, 1]; periods=(2,), links=((1, 2),))
    @test_throws ArgumentError LatticeGeometry(ring, [0, 1]; periods=(2,), links=(direct, direct))
    @test_throws ArgumentError LatticeGeometry(ring, [0, 1]; periods=(2,), links=(direct, reverse(direct)))
    @test_throws ArgumentError LatticeLink(1, 1, (0,))
end

@testset "Oriented lattice paths and periodic winding" begin
    lattice = Lattice(2; periodic=true)
    forward = LatticeLink(1, 2, (0,))
    boundary = LatticeLink(1, 2, (-1,))
    ring = LatticeGeometry(lattice, [0, 1]; periods=(2,), links=(forward, boundary))
    @test link_index(ring, forward) == 1
    @test link_index(ring, boundary) == 2
    @test link_index(ring, reverse(boundary)) == -2

    outbound = LatticePath(ring, (forward,))
    inbound = LatticePath(ring, (-2,))
    loop = compose_paths(outbound, inbound)
    @test loop.indices == (1, -2)
    @test loop.source == loop.target == 1
    @test links(loop) == (forward, reverse(boundary))
    @test length(loop) == 2
    @test displacement(outbound) == displacement(inbound) == (1,)
    @test displacement(loop) == (2,)
    @test winding(loop) == (1,)
    @test reverse(loop).indices == (2, -1)
    @test displacement(reverse(loop)) == (-2,)
    @test winding(reverse(loop)) == (-1,)
    @test winding(compose_paths(loop, reverse(loop))) == (0,)
    identity = LatticePath(ring, (); source=1)
    @test compose_paths(identity, loop).indices == loop.indices
    @test displacement(identity) == winding(identity) == (0,)

    @test_throws ArgumentError LatticePath(ring, ())
    @test_throws ArgumentError LatticePath(ring, (1, 2))
    @test_throws ArgumentError LatticePath(ring, (3,))
    @test_throws ArgumentError LatticePath(ring, (LatticeLink(1, 2, (1,)),))
    @test_throws ArgumentError winding(outbound)
    @test_throws ArgumentError compose_paths(outbound, outbound)
    resized = LatticeGeometry(lattice, [0, 2]; periods=(4,), links=(forward, boundary))
    @test_throws ArgumentError compose_paths(outbound, LatticePath(resized, (-2,)))
end
