using LinearAlgebra: Diagonal, I, norm

@testset "Four Fibonacci anyons of total charge tau" begin
    vacuum, tau = :one, :tau
    charges = (vacuum, tau)
    fusion = Dict((tau, tau, vacuum) => 1, (tau, tau, tau) => 1)
    golden = (1 + sqrt(5.0)) / 2
    x, y = inv(golden), inv(sqrt(golden))
    local_F = Dict(
        (tau, tau, tau, tau) => [x y; y -x],
        (tau, tau, tau, vacuum) => ones(1, 1),
        (vacuum, tau, tau, tau) => ones(1, 1),
        (tau, vacuum, tau, tau) => ones(1, 1),
        (tau, tau, vacuum, tau) => ones(1, 1),
    )
    first_phase, second_phase = cis(4π / 5), cis(-3π / 5)
    local_R = Dict(vacuum => first_phase, tau => second_phase)
    sector = FusionTreeSector(:four_fibonacci, tau, tau; vacuum, fusion, charges, F=local_F, R=local_R)

    # Fix independent coordinate order by the two internal charges in postorder.
    order = [(vacuum, tau, 1, 1, 1), (tau, vacuum, 1, 1, 1), (tau, tau, 1, 1, 1)]
    trees = (:left, :inner_left, :inner_right, :right, :pairs)
    tolerance = 2e-12
    permutations = Dict(tree => begin
        paths = Tuple(getproperty(sector.paths, tree))
        @test length(paths) == 3
        @test Set(paths) == Set(order)
        [only(findall(isequal(path), order)) for path in paths]
    end for tree in trees)

    # Independent 3×3 entries for each edge of the pentagon. The last edge
    # changes which internal charge occupies the first label slot.
    mix_outer = [x 0 y; 0 1 0; y 0 -x]
    mix_inner = [1 0 0; 0 x y; 0 y -x]
    pair_to_right = [0 1 0; x 0 y; y 0 -x]
    edges = ((:inner_left, :left, mix_outer), (:inner_right, :inner_left, mix_inner),
             (:right, :inner_right, mix_outer), (:pairs, :left, mix_inner),
             (:right, :pairs, pair_to_right))
    for (target, source, reference) in edges
        target_order, source_order = permutations[target], permutations[source]
        actual = fusion_recoupling(sector, target, source)
        reverse = fusion_recoupling(sector, source, target)
        @test actual ≈ reference[target_order, source_order] atol=tolerance rtol=0
        @test reverse ≈ inv(reference)[source_order, target_order] atol=tolerance rtol=0
        @test reverse * actual ≈ I atol=tolerance rtol=0
    end
    move(target, source) = fusion_recoupling(sector, target, source)
    route_3 = move(:right, :inner_right) * move(:inner_right, :inner_left) * move(:inner_left, :left)
    route_2 = move(:right, :pairs) * move(:pairs, :left)
    @test route_3 ≈ route_2 atol=tolerance rtol=0
    expected = mix_outer * mix_inner * mix_outer
    @test route_3 ≈ expected[permutations[:right], permutations[:left]] atol=tolerance rtol=0
    @test move(:right, :left) ≈ route_3 atol=tolerance rtol=0

    R12 = Diagonal([first_phase, second_phase, second_phase])
    R34 = Diagonal([second_phase, first_phase, second_phase])
    left_generators = (R12, mix_outer' * R12 * mix_outer, mix_inner' * R34 * mix_inner)
    into_tree = (Matrix{Float64}(I, 3, 3), mix_outer, mix_inner * mix_outer, expected, mix_inner)

    for (tree, recoupling) in zip(trees, into_tree)
        basis = getproperty(sector, tree)
        actual = map(1:3) do position
            generator = sector.B[position]
            reference = recoupling * left_generators[position] * recoupling'
            matrix = ComplexF64.(numerical.(operator_matrix(generator, basis; labels=order)))
            @test matrix ≈ reference atol=tolerance rtol=0
            @test matrix' * matrix ≈ I atol=tolerance rtol=0
            for (column, label) in pairs(order)
                acted = simplify(generator * basis(label...))
                coordinates = to_numeric(acted; states=basis, labels=order)
                @test coordinates ≈ reference[:, column] atol=tolerance rtol=0
            end
            reversed = simplify(generator' * basis(first(order)...))
            @test to_numeric(reversed; states=basis, labels=order) ≈ reference'[:, 1] atol=tolerance rtol=0
            matrix
        end
        @test actual[1] * actual[3] ≈ actual[3] * actual[1] atol=tolerance rtol=0
        for i in 1:2
            left, right = actual[i], actual[i+1]
            @test norm(left * right - right * left) > 0.1
            @test left * right * left ≈ right * left * right atol=tolerance rtol=0
        end
    end

    @test_throws ArgumentError sector.left(vacuum, vacuum, 1, 1, 1)
    @test_throws ArgumentError sector.left(vacuum, tau, 1, 1, 2)
    @test_throws ArgumentError sector.B[4]
    @test_throws ArgumentError fusion_recoupling(sector, :unknown, :left)

    # This phase preserves local unitarity while changing one pentagon route.
    wrong_phase = merge(local_F, Dict((tau, vacuum, tau, tau) => fill(-1.0, 1, 1)))
    @test_throws ArgumentError FusionTreeSector(:four_bad_pentagon, tau, tau;
        vacuum, fusion, charges, F=wrong_phase, R=local_R)
    missing_block = filter(pair -> first(pair) != (tau, tau, vacuum, tau), local_F)
    @test_throws ArgumentError FusionTreeSector(:four_missing_F, tau, tau;
        vacuum, fusion, charges, F=missing_block, R=local_R)
    wrong_size = merge(local_F, Dict((tau, tau, tau, tau) => ones(1, 1)))
    @test_throws DimensionMismatch FusionTreeSector(:four_bad_F_size, tau, tau;
        vacuum, fusion, charges, F=wrong_size, R=local_R)
    @test_throws ArgumentError FusionTreeSector(:four_bad_R_norm, tau, tau;
        vacuum, fusion, charges, F=local_F, R=Dict(vacuum => 2first_phase, tau => second_phase))
    @test_throws ArgumentError FusionTreeSector(:four_too_many_paths, tau, tau;
        vacuum, fusion, charges, F=local_F, R=local_R, max_paths=2)
end

@testset "Recoupling preserves multiplicities on unaffected vertices" begin
    charge, vacuum = :a, :vacuum
    fusion = Dict((charge, charge, charge) => 2)
    # Label each vertex by the gap between its left and right leaves.
    # Swapping the local two labels preserves these gap coordinates.
    local_F = Dict((charge, charge, charge, charge) => Matrix{Int}(I, 4, 4)[:, [1, 3, 2, 4]])
    sector = FusionTreeSector(:four_spectator_multiplicities, charge, charge;
                              vacuum, fusion, F=local_F, R=Dict(charge => 1))
    orders = (left=(1, 2, 3), inner_left=(2, 1, 3), inner_right=(2, 3, 1),
              right=(3, 2, 1), pairs=(1, 3, 2))
    coordinates(tree, path) = Tuple(path[2 + findfirst(==(gap), getproperty(orders, tree))] for gap in 1:3)
    for (target, source) in ((:inner_left, :left), (:inner_right, :inner_left),
                             (:right, :inner_right), (:pairs, :left), (:right, :pairs))
        target_paths, source_paths = getproperty(sector.paths, target), getproperty(sector.paths, source)
        @test length(target_paths) == length(source_paths) == 8
        expected = [Int(coordinates(target, t) == coordinates(source, s))
                    for t in target_paths, s in source_paths]
        @test fusion_recoupling(sector, target, source) == expected
    end
end
