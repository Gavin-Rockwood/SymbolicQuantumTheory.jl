using Test
using Symbolics: @variables

@testset "Uniform longitudinal Peierls probe" begin
    lattice = Lattice(2)
    declared = (LatticeLink(1, 2, (0,)), LatticeLink(1, 2, (-1,)), LatticeLink(2, 2, (1,)))
    coordinates = ((0, 0), (1, 1))
    geometry = LatticeGeometry(lattice, coordinates; periods=((4, 0),), links=declared)
    modes = FermionModes(:peierls_probe, lattice)
    labels = [(1, 0), (0, 1)]
    matrix(expr) = ComplexF64.(numerical.(operator_matrix(expr, modes.fock; labels)))
    weights = (2 + im, -1 + 2im, 3 + 5im)
    amplitude = (g, link) -> weights[link_index(g, link)]
    direction = (2, -1)
    projections = (1, -7, 8)
    calls = Ref(0)
    result = peierls_probe(modes, geometry, direction, (g, link) -> begin
        calls[] += 1
        return amplitude(g, link)
    end)
    @test calls[] == length(declared)
    H0, J, K = map(matrix, result)
    @test H0 ≈ matrix(hopping_hamiltonian(modes, geometry, amplitude))
    @test J ≈ sum(projections[i] * matrix(bond_current(modes, geometry, i, amplitude))
                  for i in eachindex(declared))
    @test H0 ≈ H0'
    @test J ≈ J'
    @test K ≈ K'

    function shifted(A)
        return matrix(hopping_hamiltonian(modes, geometry, (g, link) -> begin
            i = link_index(g, link)
            return weights[i] * cis(A * projections[i])
        end))
    end
    step = 1e-5
    @test J ≈ -(shifted(step) - shifted(-step)) / (2step) atol=2e-6 rtol=0
    @test K ≈ (shifted(step) + shifted(-step) - 2H0) / step^2 atol=2e-5 rtol=0
    @test J[2, 2] ≈ 2projections[3] * imag(weights[3])
    @test K[2, 2] ≈ -2projections[3]^2 * real(weights[3])

    reversed = LatticeGeometry(lattice, coordinates; periods=((4, 0),), links=map(reverse, declared))
    reverse_amplitude = (g, link) -> conj(weights[link_index(g, link)])
    reversed_result = peierls_probe(modes, reversed, direction, reverse_amplitude)
    @test all(isapprox(a, b) for (a, b) in zip(map(matrix, reversed_result), (H0, J, K)))

    chain = LatticeGeometry(lattice, (0, 1); periods=(2,), links=((1, 2, (0,)), (1, 2, (-1,))))
    cancellation = peierls_probe(modes, chain, 1)
    @test iszero(matrix(cancellation.J))
    @test matrix(cancellation.K) ≈ -matrix(cancellation.H0)

    @variables scale
    symbolic = peierls_probe(modes, geometry, (2scale, -scale), amplitude)
    fixed = map(expr -> matrix(substitute(expr, Dict(scale => 3))), symbolic)
    @test fixed.H0 ≈ H0
    @test fixed.J ≈ 3J
    @test fixed.K ≈ 9K
    @test_throws DimensionMismatch peierls_probe(modes, geometry, 1)
    @test_throws ArgumentError peierls_probe(modes, geometry, (Inf, 1))
end
