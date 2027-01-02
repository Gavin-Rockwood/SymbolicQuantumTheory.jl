using Test
using Symbolics: @variables

hopping_test_matrix(H, modes, labels) =
    ComplexF64.(numerical.(operator_matrix(H, modes.fock; labels)))

@testset "Hopping depends on geometry, with shared site algebra" begin
    lattice = Lattice(3)
    modes = BosonModes(:embedded_chain, lattice)
    @test modes.space == BosonModes(:embedded_chain, 3).space
    @test simplify(modes.a[2] * modes.fock(2 => 1)) == modes.vacuum
    labels = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    unit_reference = [0 1 0; 1 0 1; 0 1 0]
    amplitude = (geometry, link) -> inv(only(displacement(geometry, link))^2)
    for spacing in (1//1, 3//1)
        geometry = LatticeGeometry(lattice, [0, spacing, 2spacing])
        H = hopping_hamiltonian(modes, geometry, amplitude)
        @test hopping_test_matrix(H, modes, labels) ≈ unit_reference / spacing^2
        @test operator_matrix(H, modes.fock; labels)[2, 1] == inv(spacing^2)
        @test domain(H) == codomain(H) == Set((modes.space,))
    end

    @variables symbolic_spacing
    geometry = LatticeGeometry(lattice, [0, symbolic_spacing, 2symbolic_spacing])
    H = hopping_hamiltonian(modes, geometry, (g, link) -> only(displacement(g, link)))
    @test hopping_test_matrix(substitute(H, Dict(symbolic_spacing => 3)), modes, labels) ≈
          3unit_reference
    guarded_hopping = hopping_hamiltonian(modes, geometry,
        (g, link) -> guarded_divide(1, only(displacement(g, link))))
    @test Assumption(symbolic_spacing, Nonzero()) in domain_conditions(guarded_hopping)
    @test hopping_test_matrix(substitute(guarded_hopping, Dict(symbolic_spacing => 2)),
                              modes, labels) ≈ unit_reference / 2

    fermions = FermionModes(:embedded_fermions, lattice)
    long_hop = LatticeGeometry(Lattice(3, [(1, 3)]), [0, 1, 2])
    @test hopping_test_matrix(hopping_hamiltonian(fermions, long_hop), fermions,
                              [(1, 1, 0), (0, 1, 1)]) ≈ [0 -1; -1 0]
    bosons = BosonModes(:enhanced_hop, 2)
    bond = LatticeGeometry(Lattice(2), [0, 1])
    @test hopping_test_matrix(hopping_hamiltonian(bosons, bond), bosons,
                              [(2, 0), (1, 1)]) ≈ sqrt(2) * [0 1; 1 0]
end

@testset "Parallel image paths and Hermitian completion" begin
    ring = Lattice(2; periodic=true)
    modes = FermionModes(:embedded_ring, ring)
    direct, image = LatticeLink(1, 2, (0,)), LatticeLink(1, 2, (-1,))
    geometry = LatticeGeometry(ring, [0, 1]; periods=(2,), links=(direct, image))
    visited = []
    weights = Dict(direct => 2 + im, image => 3 - 4im)
    H = hopping_hamiltonian(modes, geometry, (_, link) -> begin
        push!(visited, link)
        weights[link]
    end)
    labels = [(1, 0), (0, 1)]
    @test visited == [direct, image]
    @test hopping_test_matrix(H, modes, labels) ≈ [0 5+3im; 5-3im 0]
    reversed_geometry = LatticeGeometry(ring, [0, 1]; periods=(2,),
                                        links=reverse.((direct, image)))
    reversed_H = hopping_hamiltonian(modes, reversed_geometry,
                                     (_, link) -> conj(weights[reverse(link)]))
    @test hopping_test_matrix(reversed_H, modes, labels) ≈ [0 5+3im; 5-3im 0]
    winding_loop = LatticePath(geometry, (direct, reverse(image)))
    @test winding(winding_loop) == (1,)
    @test hopping_loop_product(winding_loop, (_, link) -> weights[link]) ==
          (2 + im) * (3 + 4im)
    @test_throws DimensionMismatch hopping_hamiltonian(FermionModes(:too_many, 3), geometry)
    @test_throws ArgumentError hopping_hamiltonian(modes, geometry, Inf)
    @test_throws ArgumentError hopping_hamiltonian(modes, geometry, (_, _) -> :invalid)

    single = BosonModes(:periodic_single_site, 1)
    cell = LatticeGeometry(Lattice(1; periodic=true), [0]; periods=(4,),
                           links=(LatticeLink(1, 1, (1,)),))
    @test hopping_test_matrix(hopping_hamiltonian(single, cell, 2 + im), single,
                              [(0,), (1,), (2,)]) ≈ [0 0 0; 0 4 0; 0 0 8]
    isolated = LatticeGeometry(Lattice(1), [0])
    empty_hopping = hopping_hamiltonian(single, isolated)
    @test domain(empty_hopping) == codomain(empty_hopping) == Set((single.space,))
    @test hopping_test_matrix(empty_hopping, single, [(0,), (1,)]) == zeros(2, 2)
end

@testset "Four-hop loop product and site rephasing" begin
    declared = ((1, 2), (2, 3), (3, 4), (1, 4))
    geometry = LatticeGeometry(Lattice(4, declared), [(0, 0), (1, 0), (1, 1), (0, 1)];
                               links=declared)
    loop = LatticePath(geometry, (1, 2, 3, -4))
    weights = Dict(zip(links(geometry), (2 + im, 1 - 2im, 3im, 1 + im)))
    expected = (2 + im) * (1 - 2im) * 3im * (1 - im)
    amplitude = (_, link) -> weights[link]
    @test displacement(loop) == (0, 0)
    @test hopping_loop_product(loop, amplitude) == expected
    @test hopping_loop_product(reverse(loop), amplitude) == conj(expected)
    gauge = (1, im, -1, -im)
    rephased = (_, link) -> gauge[link.target] * weights[link] * conj(gauge[link.source])
    @test hopping_loop_product(loop, rephased) == expected
    @test hopping_flux_phase(loop, amplitude) ≈ expected / abs(expected)
    @test hopping_flux_phase(reverse(loop), rephased) ≈ conj(expected) / abs(expected)

    visited = []
    @test hopping_loop_product(compose_paths(loop, loop), (_, link) -> begin
        push!(visited, link)
        weights[link]
    end) == expected^2
    @test visited == collect(links(geometry))
    @test hopping_loop_product(loop, 0) == 0
    @test_throws DomainError hopping_flux_phase(loop, 0)
    @test_throws ArgumentError hopping_loop_product(LatticePath(geometry, (1,)), amplitude)

    @variables coupling
    first_edge = first(links(geometry))
    guarded_weight = (_, link) -> link == first_edge ? guarded_divide(1, coupling) : 0
    for path in (loop, reverse(loop))
        @test Assumption(coupling, Nonzero()) in
              domain_conditions(hopping_loop_product(path, guarded_weight))
    end
end

@testset "Plaquette and vertex stars use the same edge IDs" begin
    declared = ((1, 2), (2, 3), (3, 4), (1, 4), (1, 5), (5, 6), (6, 7), (6, 8))
    geometry = LatticeGeometry(Lattice(8, declared),
        [(0, 0), (1, 0), (1, 1), (0, 1), (-1, 0), (-2, 0), (-3, 0), (-2, 1)];
        links=declared)
    plaquette = LatticePath(geometry, (1, 2, 3, -4))
    boundary_ids = Set(abs.(plaquette.indices))
    stars = map((1, 6)) do site
        Set(link_index(geometry, link) for link in links(geometry)
            if site in (link.source, link.target))
    end
    @test map(star -> length(intersect(boundary_ids, star)), stars) == (2, 0)
    @algebra EdgePauli begin
        @operator X Y Z
        @products begin
            X * Z => -im * Y
            Z * X => im * Y
        end
    end
    qubits = ntuple(i -> EdgePauli(Symbol(:lattice_edge_, i)), length(links(geometry)))
    Z_boundary = prod(qubits[i].Z for i in sort!(collect(boundary_ids)))
    for star in stars
        X_star = prod(qubits[i].X for i in sort!(collect(star)))
        @test simplify(Z_boundary * X_star) == simplify(X_star * Z_boundary)
    end
end
