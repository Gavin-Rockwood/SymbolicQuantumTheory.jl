using LinearAlgebra: kron

@testset "Ordered unlike-charge fusion exchanges" begin
    # A pointed Z₃×Z₃ model with a nonsymmetric bicharacter. The cochain
    # rephases vertices, yielding nonconstant F data in the ordered bases.
    coordinates = [(i, j) for i in 0:2 for j in 0:2]
    names = Dict(x => Symbol("z", x[1], x[2]) for x in coordinates)
    group = Dict(charge => x for (x, charge) in names)
    charges = Tuple(names[x] for x in coordinates)
    vacuum = names[(0, 0)]
    add(a, b) = names[mod.(group[a] .+ group[b], 3)]
    physical_R(a, b) = cis(2π * group[a][1] * group[b][2] / 3)
    function vertex_phase(a, b)
        (a == vacuum || b == vacuum) && return 1.0 + 0.0im
        x, y = group[a], group[b]
        return cis(0.17 * (x[1] + 2x[2]) * (1 + y[1] + 3y[2])^2)
    end
    left_gauge(order) = vertex_phase(order[1], order[2]) *
                        vertex_phase(add(order[1], order[2]), order[3])
    right_gauge(order) = vertex_phase(order[2], order[3]) *
                         vertex_phase(order[1], add(order[2], order[3]))
    a, b, c = map(x -> names[x], ((1, 0), (1, 1), (0, 2)))
    initial_order = (a, b, c)
    orders = ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a))
    total = foldl(add, initial_order)
    fusion = Dict((x, y, add(x, y)) => 1 for x in charges for y in charges)
    F = Dict((order..., total) => fill(right_gauge(order) / left_gauge(order), 1, 1)
             for order in orders)
    R = Dict((x, y, add(x, y)) => physical_R(x, y) * vertex_phase(x, y) / vertex_phase(y, x)
             for x in charges for y in charges)
    model = OrderedFusionSector(:test_ordered_fusion, initial_order, total; vacuum, fusion, charges, F, R)
    tolerance = 2e-12

    swapped(order, i) = ntuple(j -> order[j == i ? i+1 : j == i+1 ? i : j], 3)
    expected(order, i) = physical_R(order[i], order[i+1]) *
                         left_gauge(order) / left_gauge(swapped(order, i))
    ket(order) = model[order].left(only(model[order].left_paths)...)
    function amplitude(expr, order)
        coordinates = to_numeric(expr; states=model[order].left, labels=collect(model[order].left_paths))
        return only(coordinates)
    end
    matrix(expr, source, target) =
        ComplexF64.(numerical.(operator_matrix(expr, model[target].left, model[source].left;
            rows=collect(model[target].left_paths), cols=collect(model[source].left_paths))))

    @test length(Set(model[order].space for order in orders)) == 6
    @test abs(physical_R(a, b) - physical_R(b, a)) > 0.1
    for order in orders, i in 1:2
        destination = swapped(order, i)
        exchange = fusion_exchange(model, order, i)
        inverse = fusion_exchange(model, destination, i; inverse=true)
        @test domain(exchange) == Set((model[order].space,))
        @test codomain(exchange) == Set((model[destination].space,))
        @test domain(inverse) == codomain(exchange)
        @test codomain(inverse) == domain(exchange)
        @test matrix(exchange, order, destination) ≈ fill(expected(order, i), 1, 1) atol=tolerance rtol=0
        acted = simplify(exchange * ket(order))
        @test amplitude(acted, destination) ≈ expected(order, i) atol=tolerance rtol=0
        @test amplitude(simplify(inverse * acted), order) ≈ 1 atol=tolerance rtol=0
        @test matrix(inverse, destination, order) ≈ matrix(exchange', destination, order) atol=tolerance rtol=0
    end

    for i in 1:2
        destination = swapped(initial_order, i)
        source, target = model[initial_order], model[destination]
        right_exchange = fusion_exchange(model, initial_order, i; basis=:right)
        acted = simplify(right_exchange * source.right(only(source.right_paths)...))
        expected_right = physical_R(initial_order[i], initial_order[i+1]) *
                         right_gauge(initial_order) / right_gauge(destination)
        @test only(to_numeric(acted; states=target.right, labels=collect(target.right_paths))) ≈
              expected_right atol=tolerance rtol=0
        @test only(source.F) ≈ right_gauge(initial_order) / left_gauge(initial_order) atol=tolerance rtol=0
    end

    first_destination = swapped(initial_order, 1)
    first_exchange = fusion_exchange(model, initial_order, 1)
    next_positive = fusion_exchange(model, first_destination, 1)
    double = expected(first_destination, 1) * expected(initial_order, 1)
    @test abs(double - 1) > 0.1
    @test matrix(next_positive * first_exchange, initial_order, initial_order) ≈ fill(double, 1, 1) atol=tolerance rtol=0
    @test matrix(first_exchange' * first_exchange, initial_order, initial_order) ≈ ones(1, 1) atol=tolerance rtol=0
    wrong = (a, c, b)
    @test_throws DimensionMismatch matrix(first_exchange, wrong, first_destination)

    function positive_word(positions)
        current = initial_order
        state = ket(current)
        word = nothing
        for position in positions
            generator = fusion_exchange(model, current, position)
            state = simplify(generator * state)
            word = word === nothing ? generator : generator * word
            current = swapped(current, position)
        end
        return (; current, state, word)
    end
    left_word = positive_word((1, 2, 1))
    right_word = positive_word((2, 1, 2))
    final_order = (c, b, a)
    final_phase = physical_R(a, b) * physical_R(a, c) * physical_R(b, c) *
                  left_gauge(initial_order) / left_gauge(final_order)
    @test left_word.current == right_word.current == final_order
    @test codomain(left_word.word) == codomain(right_word.word) == Set((model[final_order].space,))
    @test amplitude(left_word.state, final_order) ≈ final_phase atol=tolerance rtol=0
    @test amplitude(right_word.state, final_order) ≈ final_phase atol=tolerance rtol=0
    @test matrix(left_word.word, initial_order, final_order) ≈ fill(final_phase, 1, 1) atol=tolerance rtol=0
    @test matrix(right_word.word, initial_order, final_order) ≈ fill(final_phase, 1, 1) atol=tolerance rtol=0

    repeated_order = (b, b, c)
    repeated_total = foldl(add, repeated_order)
    repeated_F = Dict((order..., repeated_total) => fill(right_gauge(order) / left_gauge(order), 1, 1)
                      for order in (repeated_order, (b, c, b), (c, b, b)))
    repeated = OrderedFusionSector(:test_repeated_order, repeated_order, repeated_total;
                                    vacuum, fusion, charges, F=repeated_F, R)
    repeated_view = repeated[repeated_order]
    same_order_exchange = fusion_exchange(repeated, repeated_order, 1)
    @test domain(same_order_exchange) == codomain(same_order_exchange) == Set((repeated_view.space,))
    @test only(numerical.(operator_matrix(same_order_exchange, repeated_view.left))) ≈
          physical_R(b, b) atol=tolerance rtol=0

    @test_throws ArgumentError fusion_exchange(model, initial_order, 3)
    @test_throws ArgumentError fusion_exchange(model, (a, a, b), 1)
    missing_F = filter(pair -> first(pair) != (initial_order..., total), F)
    @test_throws ArgumentError OrderedFusionSector(:test_missing_ordered_F, initial_order, total;
        vacuum, fusion, charges, F=missing_F, R)
    wrong_R = merge(R, Dict((a, b, add(a, b)) => 2R[(a, b, add(a, b))]))
    @test_throws ArgumentError OrderedFusionSector(:test_bad_ordered_R, initial_order, total;
        vacuum, fusion, charges, F, R=wrong_R)
end

@testset "Ordered exchange multiplicity blocks" begin
    vacuum, a, b, c, intermediate, total = :vacuum, :a, :b, :c, :x, :d
    particles = (a, b, c)
    order = particles
    orders = ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a))
    fusion = Dict((left, right, intermediate) => 2
                  for left in particles for right in particles if left != right)
    for charge in particles
        fusion[(intermediate, charge, total)] = 2
        fusion[(charge, intermediate, total)] = 2
    end
    F = Dict((source..., total) => [Int(i == j) for i in 1:4, j in 1:4] for source in orders)
    X = [0 1; 1 0]
    Z = [1 0; 0 -1]
    unit = [1 0; 0 1]
    phase = Dict((left, right) => cis(0.17i + 0.23j)
                 for (i, left) in enumerate(particles) for (j, right) in enumerate(particles) if i != j)
    R = Dict((left, right, intermediate) => p * X for ((left, right), p) in phase)
    model = OrderedFusionSector(:ordered_multiplicity, order, total; vacuum, fusion, F, R)
    labels = [(intermediate, μ, ν) for μ in 1:2 for ν in 1:2]
    source = model[order]
    @test Set(source.left_paths) == Set(labels)
    for (position, destination) in ((1, (b, a, c)), (2, (a, c, b)))
        target = model[destination]
        exchange = fusion_exchange(model, order, position)
        reference = phase[(order[position], order[position+1])] * kron(X, unit)
        actual = ComplexF64.(numerical.(operator_matrix(exchange, target.left, source.left;
                                                        rows=labels, cols=labels)))
        @test size(actual) == (4, 4)
        @test actual ≈ reference atol=2e-12 rtol=0
        for (column, (channel, μ, ν)) in pairs(labels)
            acted = simplify(exchange * source.left(channel, μ, ν))
            @test to_numeric(acted; states=target.left, labels) ≈ reference[:, column] atol=2e-12 rtol=0
        end
    end
    # All local blocks are unitary, but the two braid sequences have
    # opposite orders of the X and Z factors.
    inconsistent = Dict((left, right, intermediate) =>
                        (c ∉ (left, right) ? X : b ∉ (left, right) ? Z : unit)
                        for (left, right) in keys(phase))
    @test_throws ArgumentError OrderedFusionSector(:ordered_bad_braid, order, total;
                                                   vacuum, fusion, F, R=inconsistent)
end
