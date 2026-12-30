function scheduling_cases()
    @testset "Operator identities and scalar offsets across systems" begin
        @algebra IdentityProbe begin
            @operator A :hermitian
            @operator B :hermitian
        end
        q, r = IdentityProbe(:identity_q), IdentityProbe(:identity_r)
        iq, ir = operator(identitymap(q.space)), operator(identitymap(r.space))
        joint = iq * ir
        H = q.A + r.B
        @variables c
        @test domain(H + c) == codomain(H + c) == Set((q.space, r.space))
        @test simplify(iq + ir) == 2joint
        @test simplify(H + c) == H + c * joint
        @test simplify(iq + H + ir) == 2joint + H
        @test simplify(iq - ir) == simplify(0 * joint)
        @test domain(simplify(iq - ir)) == domain(joint)
        @test simplify(iq * ir * iq) == joint
        @test simplify(q.A * ir * iq * q.B) == q.A * ir * q.B
        @test simplify(QExpr(2) + 3) == 5
        @test_throws DimensionMismatch domain(ket(:v, q.space) + 2)
    end

    @testset "Basis product normalization stays within a product revision" begin
        @algebra BasisNormalizationRevision begin
            @operator a
            @order a' a
            @commutators begin
                [a, a'] => 1
            end
            @basis number(n ∈ ℕ₀) begin
                @action a' => sqrt(n + 1) * number(n + 1)
            end
        end
        q = BasisNormalizationRevision(:basis_normalization_revision)
        input = q.a' * q.a
        changed = 2 * q.a' * q.a
        ctx = SQT.SimplificationContext(q, Relations(), Ref(100))
        visit = SQT.SimplificationVisit(input, ctx)
        @test SQT.scheduled_action(input, ctx, q, Ref(100), visit) === nothing
        @test first(visit.basis_normalization) === input
        @test last(visit.basis_normalization) == input
        @test SQT.scheduled_coefficient(input, ctx, q, nothing, visit; distribute=true, spent=Ref(0)) === nothing
        @test SQT.scheduled_coefficient(changed, ctx, q, nothing, visit; distribute=true, spent=Ref(0)) === nothing
        @test simplify(changed) == changed
    end

    @testset "Held functions leave adjacent rules eligible" begin
        @algebra HeldProbe begin
            @operator A
            @operator X :hermitian :unitary
        end
        (; A, X) = HeldProbe
        unit = operator(identitymap(HeldProbe.space))
        @variables p
        @test simplify(X * X) == unit
        @test simplify(cos(A); max_steps=0) == cos(A)
        @test_throws ArgumentError simplify(QExpr(2) * QExpr(3); max_steps=0)
        for held in (sin(A), cos(A), exp(A), A^p)
            for (input, expected) in ((held + X*X, held + unit), (X*X + held, unit + held),
                                       (held * X*X, held), (X*X * held, held))
                @test simplify(input) == expected
                @test simplify(expected) == expected
            end
            @test simplify(X * held * X) == X * held * X
        end
        for (input, expected) in ((A^2 + X*X, A^2 + unit), (X*X + A^2, unit + A^2),
                                   (A^2 * X*X, A^2), (X*X * A^2, A^2))
            @test simplify(input) == expected
        end
    end

    @testset "Ordering revisits both changed products" begin
        @algebra OrderedProbe begin
            @operator A B C D E
            @commutators begin
                [B, A] => C
            end
            @products begin
                C * D => E
            end
            @order A B
        end
        (; A, B, C, D, E) = OrderedProbe
        input, expected = B*A*D, A*B*D + E
        @test simplify(input) == expected
        @test simplify(expected) == expected
        @test simplify(A*B*D) == A*B*D
        trace = order_operators(input, (A, B); trace=true)
        @test trace.expression == A*B*D + C*D
        @test only(trace.steps).pair == (B, A)
        @test isempty(trace.unresolved)

        @algebra ChainProbe begin
            @operator A B C D E F G
            @commutators begin
                [B, A] => C
            end
            @products begin
                C * D => E
                B * D => F
                A * F => G
            end
            @order A B
        end
        chain = ChainProbe
        @test simplify(chain.B*chain.A*chain.D) == chain.G + chain.E
        @test simplify(chain.G + chain.E) == chain.G + chain.E
        held = cos(chain.G)
        @test simplify(held * (chain.D + chain.B*chain.A*chain.D)) ==
              held * (chain.D + chain.G + chain.E)
    end

    @testset "Ordering limits apply to the surrounding sum" begin
        @algebra CapProbe begin
            @operator A B C
            @commutators begin
                [B, A] => 1
            end
            @order A B
        end
        (; A, B, C) = CapProbe
        @test simplify(B * B * A; max_steps=2) == A * B * B + 2B
        @test_throws ArgumentError simplify(B * B * A; max_steps=1)
        @test simplify(B * A + B * A; max_steps=2) ==
              2A * B + 2operator(identitymap(CapProbe.space))
        spectators = fill(C, 4095)
        for term in (B * A, -(B * A))
            @test_throws "max_terms" simplify(SQT.ordered_sum([term; spectators], CapProbe))
        end
    end

    @testset "Large sum keeps the position of an expanded child" begin
        @algebra LargeSumProbe begin
            @operator A B C
        end
        (; A, B, C) = LargeSumProbe
        summands = [QExpr(n) * C for n in 1:96]
        parent = SQT.ordered_sum(summands, LargeSumProbe)
        rebuilt = SQT.rebuild_ordering_correction(parent, A + B, 43, true)
        @test length(rebuilt.arguments) == 97
        @test rebuilt.arguments[43:44] === (A, B)
        @test rebuilt.arguments[1:42] === parent.arguments[1:42]
        @test rebuilt.arguments[45:end] === parent.arguments[44:end]
    end

    @testset "A held function preserves an enclosing restriction" begin
        @algebra RestrictedProbe begin
            @operator A
            @operator X :hermitian :unitary
        end
        (; A, X) = RestrictedProbe
        H = RestrictedProbe.space
        D = dense_domain(H, VectorSpace(:held_restriction_core, ComplexField()))
        R = operator(Map(:R, Hom(D, H)))
        ψ = ket(:ψ, H)
        original = R * cos(A) * X * X * ψ
        facts = Relations()
        pending = SQT.joint_domain_conditions(original, facts)
        @test !isempty(pending)
        @test !isequal(pending, SQT.joint_domain_conditions(R * cos(A) * ψ, facts))
        result = simplify(original)
        @test result == original
        @test isequal(SQT.joint_domain_conditions(result, facts), pending)
    end

    @testset "An ordering exchange can return its input" begin
        @algebra DirectCycleProbe begin
            @operator A B
            @order A B
        end
        (; A, B) = DirectCycleProbe
        word = B * A
        bracket = commutator(B, A)
        facts = extend(Relations(), RewriteRule(bracket, 2bracket - bracket))
        @test_throws "cycle" order_operators(word; relations=facts, max_steps=10)
        @test_throws "cycle" simplify(word, facts; max_steps=10)
        @test_throws "max_steps" simplify(word, facts; max_steps=0)
    end

    @testset "Cycles across rule families" begin
        @algebra CycleProbe begin
            @operator A B
            @commutators begin
                [B, A] => 0
            end
            @products begin
                A * B => B * A
            end
            @order A B
        end
        error = try
            simplify(CycleProbe.B * CycleProbe.A)
            nothing
        catch err
            err
        end
        @test error isa ArgumentError
        diagnostic = sprint(showerror, error)
        @test all(word -> occursin(word, diagnostic), ("cycle", "product", "ordering"))
    end
end
