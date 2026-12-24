using Symbolics: @variables

@testset "Occupation-sector matrix blocks" begin
    b = BosonModes(:sector_hopping, 2)
    one_particle, two_particles = sector(b, 1), sector(b, 2)
    lower, raise = b.a[2], b.a[1]'
    hop = raise * lower
    as_complex(A) = ComplexF64.(numerical.(A))
    down = as_complex(operator_matrix(lower, one_particle, two_particles))
    up = as_complex(operator_matrix(raise, two_particles, one_particle))
    block = as_complex(operator_matrix(hop, two_particles))
    @test down ≈ [0 1 0; 0 0 sqrt(2)]
    @test up ≈ [sqrt(2) 0; 0 1; 0 0]
    @test block ≈ [0 sqrt(2) 0; 0 0 sqrt(2); 0 0 0]
    @test block ≈ up * down
    @test iszero(operator_matrix(raise, two_particles) * operator_matrix(lower, two_particles))
    @test isequal(operator_matrix(lower, one_particle, two_particles),
        operator_matrix(lower, b.fock; rows=[(1,0), (0,1)], cols=[(2,0), (1,1), (0,2)]))

    mixed = b.N[1] + lower
    @test particle_change(mixed) === nothing
    @test as_complex(operator_matrix(mixed, sector(b, 1:2), two_particles)) ≈
          [0 1 0; 0 0 sqrt(2); 2 0 0; 0 1 0; 0 0 0]

    f = FermionModes(:sector_fermion, 2)
    empty = sector(f, 3)
    @test size(operator_matrix(f.c[1], sector(f, 2), empty)) == (1, 0)
    @test size(operator_matrix(f.c[1]', empty, sector(f, 2))) == (0, 1)
    @test operator_matrix(f.c[2], sector(f, 1), sector(f, 2)) == reshape([-1, 0], 2, 1)

    anyons = multiparticle(π/2, 2; name=:sector_anyon)
    @test operator_matrix(anyons.a[2], sector(anyons, 1), sector(anyons, 2))[1,2] == -im
    @test operator_matrix(anyons.a[2]', sector(anyons, 2), sector(anyons, 1))[2,1] == im
end

@testset "Sector matrix endpoints" begin
    @variables L
    for b in (BosonModes(:sector_unspecified), BosonModes(:sector_symbolic, L))
        vacuum = sector(b, 0)
        @test operator_matrix(b.a[1] * b.a[1]', vacuum) == [1;;]
        @test_throws ArgumentError operator_matrix(b.N[1], sector(b, 1))
    end

    source = BosonModes(:source_sector_parent, 2)
    other = BosonModes(:other_sector_parent, 2)
    one_particle = sector(source, 1)
    @test_throws DimensionMismatch operator_matrix(source.N[1], one_particle, sector(other, 1))
    @test_throws ArgumentError operator_matrix(source.N[1], one_particle; labels=[(0,1), (1,0)])
    @test_throws ArgumentError operator_matrix(source.a[1], sector(source, 0), one_particle;
                                               cols=[(0,1), (1,0)])
end

@testset "Total cutoff and local cap" begin
    uncapped = BosonModes(:sector_uncapped, 2)
    capped = multiparticle(0, 2; max_occupation=2, name=:sector_capped)
    cutoff = sector(uncapped, 0:2)
    @test length(cutoff) == 6
    @test occupation_labels(cutoff) == [(0,0), (1,0), (0,1), (2,0), (1,1), (0,2)]
    @test length(sector(capped, 0:4)) == 9

    ladder = uncapped.a[1]
    exact = operator_matrix(commutator(ladder, ladder'), cutoff)
    compressed = ComplexF64.(numerical.(operator_matrix(ladder, cutoff)))
    capped_block = operator_matrix(commutator(capped.a[1], capped.a[1]'), sector(capped, 0:2))
    @test exact == [Int(i == j) for i in 1:6, j in 1:6]
    cutoff_diagonal = [1, 1, 1, -2, -1, 0]
    @test compressed * compressed' - compressed' * compressed ≈
          [i == j ? cutoff_diagonal[i] : 0 for i in 1:6, j in 1:6]
    capped_diagonal = [1, 1, 1, -2, 1, 1]
    @test capped_block == [i == j ? capped_diagonal[i] : 0 for i in 1:6, j in 1:6]
end
