using Test
using Symbolics: @variables

current_test_matrix(expr, modes, labels) =
    ComplexF64.(numerical.(operator_matrix(expr, modes.fock; labels)))

@testset "Oriented particle bond currents" begin
    lattice = Lattice(3, ((1, 2), (1, 3), (2, 3)))
    declared = (LatticeLink(1, 2, (0,)), LatticeLink(1, 2, (-1,)),
                LatticeLink(3, 1, (0,)), LatticeLink(2, 3, (0,)),
                LatticeLink(1, 1, (1,)))
    geometry = LatticeGeometry(lattice, [0, 1, 2]; periods=(3,), links=declared)
    coefficients = (2 + im, 3 - 2im, 1 + 2im, -1 + im, 2 + 3im)
    amplitude = (_, link) -> coefficients[link_index(geometry, link)]
    common = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
    boson = BosonModes(:continuity_boson, lattice)
    fermion = FermionModes(:continuity_fermion, lattice)
    cases = ((boson, vcat(common, [(2, 0, 0), (0, 2, 0), (0, 0, 2)])),
             (fermion, common))
    hbar = 3//2
    for (modes, labels) in cases
        entries(expr) = current_test_matrix(expr, modes, labels)
        H = entries(hopping_hamiltonian(modes, geometry, amplitude))
        currents = map(eachindex(declared)) do i
            entries(bond_current(modes, geometry, i, amplitude; hbar))
        end
        @test all(J -> J ≈ J', currents)
        @test currents[1] != currents[2]
        @test entries(bond_current(modes, geometry, reverse(declared[2]), amplitude; hbar)) ≈ -currents[2]
        @test entries(bond_current(modes, geometry, -2, amplitude; hbar)) ≈ -currents[2]
        @test entries(bond_current(modes, geometry, 1, amplitude)) ≈ hbar * currents[1]
        @test !iszero(currents[end])
        for vertex in sites(geometry)
            N = entries(modes.N[vertex])
            inflow = sum(zip(declared, currents)) do (link, J)
                ((vertex == link.target) - (vertex == link.source)) * J
            end
            @test inflow ≈ (im / hbar) * (H * N - N * H)
        end
        function phase_shifted(phase)
            return entries(hopping_hamiltonian(modes, geometry, (g, link) ->
                amplitude(g, link) * (link == declared[2] ? cis(phase) : 1)))
        end
        step = 1e-5
        derivative = (phase_shifted(step) - phase_shifted(-step)) / (2step)
        @test currents[2] ≈ -derivative / hbar atol=1e-9 rtol=0
    end

    @variables coupling planck
    guarded = bond_current(fermion, geometry, 1, guarded_divide(1 + im, coupling); hbar=planck)
    @test Assumption(coupling, Nonzero()) in domain_conditions(guarded)
    @test Assumption(planck, Nonzero()) in domain_conditions(guarded)
    fixed = substitute(guarded, Dict(coupling => 2, planck => 3))
    reference = bond_current(fermion, geometry, 1, (1 + im)/2; hbar=3)
    @test current_test_matrix(fixed, fermion, common) ≈ current_test_matrix(reference, fermion, common)
    zero_current = bond_current(fermion, geometry, 1, 0)
    @test domain(zero_current) == codomain(zero_current) == Set((fermion.space,))
    @test iszero(current_test_matrix(zero_current, fermion, common))
    @test_throws ArgumentError bond_current(fermion, geometry, 0)
    @test_throws ArgumentError bond_current(fermion, geometry, 1; hbar=im)
    @test_throws DomainError bond_current(fermion, geometry, 1; hbar=0)
end
