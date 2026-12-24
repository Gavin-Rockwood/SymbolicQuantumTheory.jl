@algebra ReferenceQubit begin
    @operator Z :hermitian
    @operator X :hermitian :unitary
    @basis state(n ∈ 0:1) begin
        @action X => state(1-n)
        @eigen Z => 1-2n
    end
    @basis skew(n ∈ 0:1) begin end
    @overlaps state skew [4//5 3//5; -3//5 4//5]
end

function reference_cases()
    @testset "Closed and open contractions" begin
        q = ReferenceQubit(:reference_overlap)
        x, u = q.state(0), q.state(1)
        v, y = ((2+im)//5) * u, x
        for (middle, weight) in ((u' * v, (2+im)//5),
                                 (u' * q.Z * v, -(2+im)//5),
                                 (u' * x, 0),
                                 (u' * q.X * v, 0))
            result = simplify(middle)
            @test result === weight
            for (expr, expected, role) in ((x * middle, weight * x, :ket),
                                           (middle * y', weight * y', :bra),
                                           (x * middle * y', weight * x * y', :operator))
                result = simplify(expr)
                @test quantum_role(result) === role
                @test domain(result) == domain(expected)
                @test codomain(result) == codomain(expected)
                @test SQT.same_joint_endpoints(result, expected)
                @test simplify(result) == result
                if iszero(weight)
                    @test result == simplify(expected)
                else
                    @test result == expected
                    @test result.algebra === q
                    @test simplify(expr') == expected'
                end
            end
        end
        a, b = ReferenceQubit(:reference_first), ReferenceQubit(:reference_second)
        written = b.state(0) * a.state(0)
        acted = simplify(b.state(0) * a.X * a.state(0))
        @test acted.arguments == (b.state(0), a.state(1))
        @test SQT.quantum_bindings(acted.algebra) == SQT.quantum_bindings(written.algebra)
        @test_throws DimensionMismatch simplify(x * u)
        @test simplify(SQT.strip_quantum_scope(q.X * x), q) == u

        H = HilbertSpace(:reference_restricted)
        D = dense_domain(H, VectorSpace(:reference_core, ComplexField()))
        path = operator(Map(:R, Hom(D, H))) * ket(:state, H)
        result = simplify(path)
        pending = domain_conditions(path)
        @test !isempty(pending)
        @test Set(domain_conditions(result)) == Set(pending)
        @test SQT.same_joint_endpoints(result, path)
    end

    @testset "Declared dual action with scoped equations" begin
        @algebra DualProbe HilbertSpace(:reference_dual; dimension=2) begin
            @operator X Y
            @adjoints X => Y
            @basis state(n ∈ 0:1) begin
                @action X => im * state(1-n)
            end
        end
        v, w = DualProbe.state(0), DualProbe.state(1)
        # The equation disables the shared contraction provider.
        facts = extend(Relations(), Equation(w' * w, QExpr(1)))
        @test simplify(v' * DualProbe.Y, facts) == -im * w'
        @test simplify(v' * DualProbe.Y * w, facts) === -im
    end

    @testset "Declared product precedence" begin
        @algebra ProductPrecedence begin
            @operator A B C D E F
            @products begin
                A * B => D
                A * B * C => E
                B * C => F
            end
        end
        (; A, B, C, D, E) = ProductPrecedence
        @test simplify(A * B * C) == E
        @test simplify(A * B * C * C) == D * C * C
    end

    @testset "Facts and prepared bindings remain local" begin
        gain = 2
        @algebra GainProbe begin
            @operator a
            @derived N = a'*a
            @basis state(n ∈ 0:4) begin
                @eigen N => gain*n
                @action a => n == 0 ? 0 : state(n-1)
                @action a' => n == 4 ? 0 : state(n+1)
            end
        end
        q = GainProbe(:reference_gain)
        other = GainProbe(q.space; gain=3)
        # The composite action has precedence over the two individual actions.
        for (binding, value) in ((q, 4), (other, 6), (q, 4))
            v = binding.state(2)
            @test simplify(binding.N * v) == value * v
        end
        @test_throws ArgumentError q.N * other.state(2)

        @variables i j denominator
        q = ReferenceQubit(:reference_facts)
        overlap = q.state(i)' * q.state(j)
        for value in (1, 0, 1)
            facts = extend(Relations(), Equation(overlap, QExpr(value)))
            @test simplify(overlap, facts) === value
            @test simplify(overlap) == delta(i, j)
        end

        guard = Assumption(denominator, Nonzero())
        guarded = guarded_divide(denominator, denominator) * q.state(0)' * q.state(1)
        @test Set(domain_conditions(simplify(guarded))) == Set((guard,))
        @test simplify(guarded, Relations(; assumptions=(guard,))) === 0

        unknown = ket(:unknown_reference_state, q.space)
        @test simplify(unknown' * q.state(0)) == unknown' * q.state(0)
    end
end

function budget_cases()
    @testset "Logical step budgets" begin
        @algebra BudgetProbe begin
            @unitary X S
            @basis state(n ∈ ℤ) begin
                @action X => state(1-n)
                @action S => state(n+1)
            end
        end
        a, b = BudgetProbe(:budget_left), BudgetProbe(:budget_right)
        ψ, ϕ = a.state(0), a.state(1)
        flips = a.X * a.X * ψ
        @test simplify(flips; max_steps=2) == ψ
        @test_throws ArgumentError simplify(flips; max_steps=1)
        repeated = a.S*ψ*b.state(0) + a.S*ψ*b.state(1)
        expected = ϕ*b.state(0) + ϕ*b.state(1)
        @test simplify(repeated; max_steps=6) == expected
        @test_throws ArgumentError simplify(repeated; max_steps=5)
    end
end
