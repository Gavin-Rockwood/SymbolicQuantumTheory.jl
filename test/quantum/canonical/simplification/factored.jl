function factored_cases()
    @testset "Complex sums with four contraction boundaries" begin
        q, a, b = map(ReferenceQubit, (:sum_overlap, :sum_left, :sum_right))
        q0, q1 = q.state(0), q.state(1)
        x, y = b.state(0) * a.state(1), a.state(0) * b.state(1)
        left = ((1+im)//2) * q0 + ((3-im)//4) * q1
        right = ((2-im)//3) * q0 + ((1+2im)//5) * q1
        left_vector = [(1+im)//2, (3-im)//4]
        right_vector = [(2-im)//3, (1+2im)//5]
        weight = left_vector' * right_vector
        for bra in (left', adjoint(left; auto=false))
            overlap = bra * right
            @test simplify(overlap) === weight
            for (expr, expected) in ((x * overlap, weight * x),
                                     (overlap * y', weight * y'),
                                     (x * overlap * y', weight * x * y'))
                result = simplify(expr)
                @test result == expected
                @test SQT.same_joint_endpoints(result, expr)
                @test simplify(result) == result
            end
        end
    end

    @testset "Declared unbounded adjoints on joint superpositions" begin
        @algebra AdjointLadder begin
            @operator a U
            @basis fock(n ∈ ℕ₀) begin
                @action a => sqrt(n) * fock(n-1)
                @action a' => sqrt(n+1) * fock(n+1)
            end
        end
        b = ReferenceQubit(:formal_adjoint_spectator)
        b0, b1 = b.state(0), b.state(1)
        a = AdjointLadder
        low, high = a.fock(0)*b0, a.fock(3)*b1
        first_weight, second_weight = (1+im)//3, (2-im)//5
        state = first_weight*low + second_weight*high
        raised = first_weight*a.fock(1)*b0 + 2*second_weight*a.fock(4)*b1
        held = adjoint(a.a; auto=false)
        @test simplify(held * state) == raised
        @test simplify(adjoint(state; auto=false) * a.a) == raised'
        @test_throws ArgumentError simplify(adjoint(a.U; auto=false) * state)

        vanishing = low + im*a.fock(0)*b1
        zero_state = simplify(a.a * vanishing)
        @test zero_state == simplify(0 * vanishing)
        @test SQT.same_joint_endpoints(zero_state, vanishing)

        @variables denominator
        requirement = Assumption(denominator, Nonzero())
        guarded = low' * held * (guarded_divide(1, denominator)*state)
        @test requirement in domain_conditions(simplify(guarded))
        @test simplify(guarded, Relations(assumptions=(requirement,))) === 0
    end

    @testset "Interleaved projections on all three-mode permutations" begin
        sites = map(ReferenceQubit, (:perm_first, :perm_second, :perm_third))
        zeroes, ones = map(q -> q.state(0), sites), map(q -> q.state(1), sites)
        weights = ((2-im)//3, -1//2, (3+im)//5)
        left = (zeroes[1], ones[2], zeroes[3])
        choices = map((z, o, w) -> w*z + o, zeroes, ones, weights)
        expected = weights[1] * weights[3]
        for order in ((1,2,3), (1,3,2), (2,1,3), (2,3,1), (3,1,2), (3,2,1))
            ket = prod(choices[i] for i in order)
            projection = prod(left[i] for i in reverse(order))
            @test simplify(projection' * ket) === expected
            @test simplify(adjoint(projection; auto=false) * ket) === expected
            @test simplify(prod(left[i]' * choices[i] for i in order)) === expected
        end
    end

    @testset "Correlations and intact spectator sums" begin
        a, b, c = map(ReferenceQubit, (:connected_left, :connected_right, :spectator))
        a0, a1, b0, b1 = a.state(0), a.state(1), b.state(0), b.state(1)
        z0, z1 = [1, 0], [0, 1]
        p = (a0*b1)'
        correlated = a0*b0 + ((2-im)//3)*a1*b1
        dense_correlated = kron(z0,z0) + ((2-im)//3)*kron(z1,z1)
        @test simplify(p * correlated) == kron(z0,z1)' * dense_correlated
        @test simplify(p * (a0+a1) * (b0+b1)) == kron(z0,z1)' * kron(z0+z1,z0+z1)
        @test simplify(a0' * correlated) == b0
        c0, c1 = c.state(0), c.state(1)
        @test simplify((a0*b1*c0)' * correlated * (c0+c1)) ==
              kron(z0,z1,z0)' * kron(dense_correlated,z0+z1)

        residual = (b0+b1) * (c0+c1)
        @test isequal(simplify(a0' * (a0+a0) * residual), 2 * residual)
        @test isequal(simplify(residual), residual)

        spectator = b.X*c.Z + b.Z*c.X
        result = simplify(a0' * (a0+a0) * spectator)
        @test result == 2 * spectator
        @test result.method === (*)
        @test last(result.arguments) == spectator
        @test simplify(result) == result

        flip = [0 1; 1 0]
        phase = [1 0; 0 -1]
        unit = [1 0; 0 1]
        bridge_matrix = kron(flip, unit) + kron(unit, phase)
        two_mode_basis = [left*right for left in (a0,a1) for right in (b0,b1)]

        state = a0*b0*c0
        acted = expand(simplify((a.X + b.Z) * state))
        three_mode_basis = [pair*extra for pair in two_mode_basis for extra in (c0,c1)]
        expected = kron(bridge_matrix * kron(z0,z0), z0)
        @test [simplify(basis_ket' * acted) for basis_ket in three_mode_basis] == expected

        bridged = simplify((a.X + b.Z) * (a0+a1) * (b0+2*b1))
        expected = bridge_matrix * kron(z0+z1,z0+2*z1)
        @test [simplify(basis_ket' * bridged) for basis_ket in two_mode_basis] == expected

        @variables denominator
        requirement = Assumption(denominator, Nonzero())
        weight = guarded_divide(1, denominator)
        pending = a0' * (a0 + weight*a1)
        result = simplify(pending)
        @test requirement in domain_conditions(result)
        facts = Relations(; assumptions=(requirement,))
        @test isempty(domain_conditions(simplify(pending, facts), facts))
    end
end

function factored_counter_cases()
    @testset "Independent projections have bounded branch work" begin
        for k in (1, 2, 4, 8, 16)
            modes = [ReferenceQubit(Symbol(:factored_, i)) for i in 1:k]
            zeroes, ones = map(q -> q.state(0), modes), map(q -> q.state(1), modes)
            known_ket = prod(2*z + o for (z, o) in zip(zeroes, ones))
            input = prod(zeroes)' * known_ket
            counts = SQT.SimplificationCounters()
            @test observed_simplification(input; counters=counts) === 2^k
            @test 0 < counts.branch_count <= 2k
            @test 0 < counts.peak_pending_branches <= counts.branch_count

            unknown = ket(:unresolved_projection, first(modes).space)
            unknown_bra = k == 1 ? unknown' : unknown' * prod(zeroes[2:end])'
            partial = unknown_bra * known_ket
            local_overlap = unknown' * (2*first(zeroes) + first(ones))
            expected = simplify(2^(k-1) * local_overlap)
            partial_counts = SQT.SimplificationCounters()
            @test observed_simplification(partial; counters=partial_counts) == expected
            # Revisiting the unresolved component adds constant work.
            @test partial_counts.branch_count <= 2k + 6
            k > 1 && @test partial_counts.branch_count > 0
            @test partial_counts.peak_pending_branches <= partial_counts.branch_count
        end
    end
end

function factored_exhaustion_cases()
    @testset "Exhausted contraction leaves its word factored" begin
        q = ReferenceQubit(:exhausted_component)
        factor = q.X + q.Z
        input = prod(fill(factor, 10)) * q.state(0)
        counts = SQT.SimplificationCounters()
        result = observed_simplification(input; max_steps=1, counters=counts)
        @test result == input
        @test result.method === (*) && result.arguments == input.arguments
        @test counts.contraction_exhaustions == 1
        @test counts.logical_cost == 0
        @test 0 < counts.branch_count < 2^10
    end
end
