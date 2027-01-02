using LinearAlgebra: Hermitian, eigmin, I
using Symbolics: Num, @variables
using Test

@testset "Finite-sector longitudinal conductivity" begin
    H = [0 -1; -1 0]
    J = [0 -im; im 0]
    K = -H
    eta, hbar, volume = 0.15, 1.4, 2.0
    frequencies = 0:0.4:2
    result = longitudinal_conductivity(H, J, K, frequencies; eta, hbar, volume)
    z = frequencies .+ im * eta
    chi = 1 ./ (hbar .* z .- 2) .- 1 ./ (hbar .* z .+ 2)
    @test result.gap ≈ 2
    @test result.diamagnetic ≈ 1
    @test result.stiffness ≈ 0 atol=1e-14
    @test result.susceptibility ≈ chi
    @test result.conductivity ≈ im .* (1 .+ chi) ./ (volume .* z)
    @test longitudinal_conductivity(H + (10^10) * I, J, K, frequencies; eta, hbar, volume).conductivity ≈ result.conductivity
    @test longitudinal_conductivity(H, J, K, frequencies[3]; eta, hbar, volume).conductivity ≈ result.conductivity[3]
    @test longitudinal_conductivity(Num.(H), J, K, frequencies; eta, hbar, volume).conductivity ≈ result.conductivity
    @variables coupling
    @test_throws ArgumentError longitudinal_conductivity([0 coupling; coupling 0], J, K, 1; eta)
    @test isempty(longitudinal_conductivity(H, J, K, Float64[]; eta).conductivity)
    single = longitudinal_conductivity(zeros(1, 1), ones(1, 1), fill(2, 1, 1), 0; eta)
    @test (single.gap, single.stiffness, single.susceptibility) == (Inf, 2, 0)
    @test single.conductivity ≈ 2/eta

    @test_throws DimensionMismatch longitudinal_conductivity(H, zeros(1, 1), K, 1; eta)
    @test_throws ArgumentError longitudinal_conductivity(zeros(2, 2), J, K, 1; eta)
    @test_throws ArgumentError longitudinal_conductivity(H, [0 1; 0 0], K, 1; eta)
    @test_throws ArgumentError longitudinal_conductivity(H, J, fill(Inf, 2, 2), 1; eta)
    @test_throws ArgumentError longitudinal_conductivity(H, J, K, [1, NaN]; eta)
    @test_throws ArgumentError longitudinal_conductivity(H, J, K, 1; eta=0)
    @test_throws ArgumentError longitudinal_conductivity(H, J, K, 1; eta, hbar=-1)
end

@testset "Peierls ring response and ground-state curvature" begin
    ring = Lattice(3; periodic=true)
    physical_links = (LatticeLink(1, 2, (0,)), LatticeLink(2, 3, (0,)), LatticeLink(3, 1, (1,)))
    geometry = LatticeGeometry(ring, [0, 1, 2]; periods=(3,), links=physical_links)
    modes = FermionModes(:conductivity_ring, ring)
    couplings = (-1.1, -0.7, -1.3 + 0.2im)
    amplitude = (g, link) -> couplings[link_index(g, link)]
    (; H0, J, K) = peierls_probe(modes, geometry, 1, amplitude)
    eta, omega = 0.2, 0.8
    result = longitudinal_conductivity(H0, J, K, sector(modes, 1), omega; eta)

    function ring_energy(phase)
        h = zeros(ComplexF64, 3, 3)
        for (link, coupling) in zip(physical_links, couplings)
            forward = coupling * cis(phase)
            h[link.target, link.source] += forward
            h[link.source, link.target] += conj(forward)
        end
        return eigmin(Hermitian(h))
    end
    step = 3e-4
    reference = (ring_energy(step) + ring_energy(-step) - 2ring_energy(0)) / step^2
    @test result.stiffness ≈ reference atol=2e-6 rtol=0
    @test abs(result.susceptibility) > 1e-3
    @test result.gap > 0
    @test real(result.conductivity) > 0

    labels = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    selected = longitudinal_conductivity(H0, J, K, modes.fock, omega; eta, labels)
    @test selected.conductivity ≈ result.conductivity
    @test selected.stiffness ≈ result.stiffness
end
