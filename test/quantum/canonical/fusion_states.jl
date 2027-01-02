using LinearAlgebra: Diagonal, I, kron, norm

@testset "Three-anyon fusion sectors" begin
    vacuum, tau = :one, :tau
    fusion = Dict(
        (vacuum, vacuum, vacuum) => 1,
        (vacuum, tau, tau) => 1,
        (tau, vacuum, tau) => 1,
        (tau, tau, vacuum) => 1,
        (tau, tau, tau) => 1,
    )
    channels = (vacuum, tau)
    golden = (1 + sqrt(5.0)) / 2
    F = [inv(golden) inv(sqrt(golden)); inv(sqrt(golden)) -inv(golden)]
    phases = ComplexF64[cis(4π / 5), cis(-3π / 5)]
    R = Diagonal(phases)
    B2 = F * R * inv(F)
    tolerance = 2e-12
    fib = FusionSector(:f2f_fibonacci, tau, tau; vacuum, fusion, channels, F, R=phases)
    @test fib.channels == channels
    @test fib.left.family.space == fib.right.family.space == fib.space

    matrix(operator, target=fib.left, source=target) =
        ComplexF64.(numerical.(operator_matrix(operator, target, source)))
    ket_coordinates(ket, family) = to_numeric(ket; states=family, labels=channels)

    @test domain(fib.B[1]) == codomain(fib.B[1]) == Set((fib.space,))
    @test domain(fib.B[2]) == codomain(fib.B[2]) == Set((fib.space,))
    @test size(matrix(fib.B[1])) == (2, 2)
    @test matrix(fib.B[1]) ≈ R atol=tolerance rtol=0
    @test matrix(fib.B[2]) ≈ B2 atol=tolerance rtol=0
    @test fib.F ≈ F atol=tolerance rtol=0
    @test fib.F' ≈ inv(F) atol=tolerance rtol=0
    @test matrix(fib.B[2]') ≈ B2' atol=tolerance rtol=0
    @test matrix(fib.B[1], fib.right) ≈ inv(F) * R * F atol=tolerance rtol=0
    @test matrix(fib.B[2], fib.right) ≈ R atol=tolerance rtol=0

    for (index, channel) in enumerate(channels)
        unit_vector = [Int(i == index) for i in 1:2]
        left = fib.left(channel)
        right = fib.right(channel)
        @test ket_coordinates(left, fib.left) == unit_vector
        @test ket_coordinates(right, fib.right) == unit_vector
        recoupled = fib.F * ket_coordinates(right, fib.right)
        @test recoupled ≈ F[:, index] atol=tolerance rtol=0
        @test fib.F' * recoupled ≈ unit_vector atol=tolerance rtol=0
        for (braid, reference) in ((fib.B[1], R), (fib.B[2], B2))
            actual = simplify(braid * left)
            @test ket_coordinates(actual, fib.left) ≈ reference[:, index] atol=tolerance rtol=0
            @test norm(ket_coordinates(actual, fib.left)) ≈ 1 atol=tolerance rtol=0
            undone = simplify(braid' * actual)
            @test ket_coordinates(undone, fib.left) ≈ unit_vector atol=tolerance rtol=0
        end
    end
    first_exchange = matrix(fib.B[1])
    second_exchange = matrix(fib.B[2])
    @test first_exchange' * first_exchange ≈ I atol=tolerance rtol=0
    @test second_exchange' * second_exchange ≈ I atol=tolerance rtol=0
    @test norm(first_exchange * second_exchange - second_exchange * first_exchange) > 0.1
    @test first_exchange * second_exchange * first_exchange ≈
          second_exchange * first_exchange * second_exchange atol=tolerance rtol=0

    # Rephasing the right basis keeps the exchanges on the left unchanged.
    # It distinguishes the inverse recoupling from reusing the forward move.
    rephased_F = F * Diagonal(cis.([0.20, -0.35]))
    @test norm(rephased_F - inv(rephased_F)) > 0.1
    rephased = FusionSector(:f2f_rephased, tau, tau; vacuum, fusion, channels,
                            F=rephased_F, R=phases)
    @test rephased.F ≈ rephased_F atol=tolerance rtol=0
    @test rephased.F' ≈ inv(rephased_F) atol=tolerance rtol=0
    @test matrix(rephased.B[2], rephased.left) ≈ B2 atol=tolerance rtol=0

    # Vacuum neutrality supplies the omitted vacuum fusion rows.
    vacuum_sector = FusionSector(:f2f_vacuum, tau, vacuum; vacuum,
                                 fusion=Dict((tau, tau, vacuum) => 1, (tau, tau, tau) => 1),
                                 channels=(tau,), F=ones(1, 1), R=phases[2:2])
    @test vacuum_sector.channels == (tau,)
    @test matrix(vacuum_sector.B[1], vacuum_sector.left) ≈ reshape(phases[2:2], 1, 1) atol=tolerance rtol=0
    @test matrix(vacuum_sector.B[2], vacuum_sector.left) ≈ reshape(phases[2:2], 1, 1) atol=tolerance rtol=0

    independent_copy = fib.F
    independent_copy[1, 1] = 0
    @test fib.F ≈ F atol=tolerance rtol=0
    remapped = fib(:f2f_fibonacci_copy)
    @test remapped.space != fib.space
    @test remapped.channels == fib.channels
    @test remapped.F == fib.F
    @test matrix(remapped.B[2], remapped.left) ≈ B2 atol=tolerance rtol=0
    @test_throws DimensionMismatch operator_matrix(fib.B[1], remapped.left)
    @test_throws ArgumentError fib.B[0]
    @test_throws ArgumentError fib.B[3]
    @test_throws ArgumentError fib.left(:forbidden)
    @test_throws ArgumentError fib.right(:forbidden)
    @test_throws ArgumentError FusionSector(:f2f_bad_channel, tau, tau; vacuum, fusion,
                                            channels=(vacuum, :forbidden), F, R=phases)
    @test_throws ArgumentError FusionSector(:f2f_duplicate, tau, tau; vacuum, fusion,
                                            channels=(tau, tau), F, R=phases)
    @test_throws ArgumentError FusionSector(:f2f_incomplete, tau, tau; vacuum, fusion,
                                            channels=(tau,), F=ones(1, 1), R=phases[2:2])
    @test_throws DimensionMismatch FusionSector(:f2f_multiplicity, tau, tau; vacuum, channels, F, R=phases,
                                                fusion=merge(fusion, Dict((tau, tau, tau) => 2)))
    @test_throws ArgumentError FusionSector(:f2f_bad_vacuum, tau, tau; vacuum, channels, F, R=phases,
                                            fusion=merge(fusion, Dict((vacuum, tau, tau) => 0)))
    asymmetric = Dict((:a, :a, :b) => 1, (:b, :a, :c) => 1)
    @test_throws ArgumentError FusionSector(:f2f_asymmetric, :a, :c; vacuum, fusion=asymmetric,
                                            channels=(:b,), F=ones(1, 1), R=[1])
    @test_throws DimensionMismatch FusionSector(:f2f_bad_F_shape, tau, tau; vacuum, fusion,
                                                channels, F=F[:, 1:1], R=phases)
    @test_throws DimensionMismatch FusionSector(:f2f_bad_R_shape, tau, tau; vacuum, fusion,
                                                channels, F, R=phases[1:1])
    @test_throws ArgumentError FusionSector(:f2f_bad_F_norm, tau, tau; vacuum, fusion,
                                            channels, F=2F, R=phases)
    @test_throws ArgumentError FusionSector(:f2f_bad_R_norm, tau, tau; vacuum, fusion,
                                            channels, F, R=2phases)
    @test_throws ArgumentError FusionSector(:f2f_bad_relation, tau, tau; vacuum, fusion,
                                            channels, F=[1 1; 1 -1] / sqrt(2), R=phases)
end

@testset "Multiplicity-resolved fusion paths and exchange blocks" begin
    charge, vacuum = :a, :vacuum
    fusion = Dict((charge, charge, charge) => 2)
    channels = (charge,)
    paths = [(charge, μ, ν) for μ in 1:2 for ν in 1:2]
    left_permutation = [3, 2, 4, 1]
    right_permutation = [2, 4, 1, 3]
    left_paths, right_paths = paths[left_permutation], paths[right_permutation]

    # Reflections with axes separated by π/3 give a two-dimensional braid
    # representation. Rephase and rotate both before adding the spectator.
    rotation(angle) = [cos(angle) -sin(angle); sin(angle) cos(angle)]
    gauge = Diagonal(cis.([0.16, -0.30])) * rotation(0.28)
    exchange = cis(0.19) * gauge * [1 0; 0 -1] * gauge'
    recoupling = gauge * rotation(π / 3) * gauge'
    one_spectator = Matrix{Float64}(I, 2, 2)
    full_R = kron(exchange, one_spectator)
    full_F = kron(recoupling, one_spectator)
    left_R = full_R[left_permutation, left_permutation]
    right_R = full_R[right_permutation, right_permutation]
    F = full_F[left_permutation, right_permutation]
    R = Dict(charge => exchange)
    tolerance = 2e-12
    sector = FusionSector(:f2f_multiple_paths, charge, charge; vacuum, fusion, channels,
                          left_paths, right_paths, F, R)
    @test Tuple(sector.left_paths) == Tuple(left_paths)
    @test Tuple(sector.right_paths) == Tuple(right_paths)
    @test sector.channels == channels
    @test sector.F ≈ F atol=tolerance rtol=0
    @test abs(exchange[1, 2]) > 0.1

    left_first = left_R
    left_second = F * right_R * inv(F)
    right_first = inv(F) * left_R * F
    right_second = right_R
    @test norm(left_first * left_second - left_second * left_first) > 0.1
    @test left_first * left_second * left_first ≈
          left_second * left_first * left_second atol=tolerance rtol=0

    shared_phase = cis(0.23)
    scalar_R = FusionSector(:f2f_scalar_multiplicity, charge, charge;
                            vacuum, fusion, channels, left_paths, right_paths, F,
                            R=[shared_phase])
    @test ComplexF64.(numerical.(operator_matrix(scalar_R.B[1], scalar_R.left; labels=left_paths))) ≈
          shared_phase * Matrix{ComplexF64}(I, 4, 4) atol=tolerance rtol=0

    for (basis, labels, generators) in ((sector.left, left_paths, (left_first, left_second)),
                                        (sector.right, right_paths, (right_first, right_second)))
        for (generator, reference) in zip((sector.B[1], sector.B[2]), generators)
            actual = ComplexF64.(numerical.(operator_matrix(generator, basis; labels)))
            default = ComplexF64.(numerical.(operator_matrix(generator, basis)))
            @test size(actual) == (4, 4)
            @test default == actual
            @test actual ≈ reference atol=tolerance rtol=0
            @test actual' * actual ≈ I atol=tolerance rtol=0
            for (column, path) in pairs(labels)
                state = simplify(generator * basis(path...))
                vector = to_numeric(state; states=basis, labels)
                @test vector ≈ reference[:, column] atol=tolerance rtol=0
            end
        end
    end

    for (braid, basis, labels) in ((sector.B[1], sector.left, left_paths),
                                   (sector.B[2], sector.right, right_paths))
        first = filter(path -> path[3] == 1, labels)
        second = filter(path -> path[3] == 2, labels)
        projected = ComplexF64.(numerical.(operator_matrix(braid, basis; rows=first, cols=second)))
        @test size(projected) == (2, 2)
        @test norm(projected) < tolerance
    end

    @algebra FusionSpectator HilbertSpace(:f2f_spectator; dimension=1) begin
        @basis basis(i ∈ 0:0) begin end
    end
    joint = (sector.left, FusionSpectator.basis)
    default_joint = ComplexF64.(numerical.(operator_matrix(sector.B[1], joint)))
    explicit_joint = ComplexF64.(numerical.(operator_matrix(sector.B[1], joint; labels=(left_paths, 0:0))))
    @test default_joint == explicit_joint
    @test default_joint ≈ left_R atol=tolerance rtol=0

    @test_throws ArgumentError sector.left(charge, 3, 1)
    @test_throws ArgumentError sector.right(charge, 1, 3)
    @test_throws ArgumentError FusionSector(:f2f_duplicate_path, charge, charge;
        vacuum, fusion, channels, left_paths=[left_paths[1:3]..., left_paths[1]], right_paths, F, R)
    @test_throws ArgumentError FusionSector(:f2f_invalid_path, charge, charge;
        vacuum, fusion, channels, left_paths, right_paths=[right_paths[1:3]..., (charge, 1, 3)], F, R)
    @test_throws ArgumentError FusionSector(:f2f_extra_exchange_block, charge, charge;
        vacuum, fusion, channels, left_paths, right_paths, F,
        R=Dict(charge => exchange, :extra => exchange))
    @test_throws DimensionMismatch FusionSector(:f2f_exchange_changes_spectator, charge, charge;
        vacuum, fusion, channels, left_paths, right_paths, F,
        R=Dict(charge => kron(one_spectator, exchange)))
    @test_throws ArgumentError FusionSector(:f2f_nonunitary_exchange_block, charge, charge;
        vacuum, fusion, channels, left_paths, right_paths, F, R=Dict(charge => 2exchange))
    @test_throws DimensionMismatch FusionSector(:f2f_spectator_phase, charge, charge;
        vacuum, fusion, channels, left_paths, right_paths, F,
        R=[cis(0.31 * ν) for (_, μ, ν) in left_paths])
end
