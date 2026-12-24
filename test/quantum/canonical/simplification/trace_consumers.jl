@algebra TraceStreamingProbe HilbertSpace(:trace_streaming; dimension=2) begin
    @basis state(n ∈ 0:1) begin end
end

function trace_consumer_cases()
    @testset "Independent and correlated trace components" begin
        a, b, c = map(TraceStreamingProbe, (:trace_left, :trace_middle, :trace_right))
        a0, a1, b0, b1, c0, c1 = a.state(0), a.state(1), b.state(0), b.state(1), c.state(0), c.state(1)
        retained = a0*a1'
        bweight, cweight = (2-im)//3, (1+im)//2
        left = b0*b0' + bweight*b1*b1'
        right = c0*c0' + cweight*c1*c1'
        independent = left * retained * right
        correlated = retained * (b0*c0*c0'*b0' + bweight*cweight*b1*c1*c1'*b1')
        left_matrix = [1 0; 0 bweight]
        right_matrix = [1 0; 0 cweight]
        correlated_matrix = [1 0 0 0; 0 0 0 0; 0 0 0 0; 0 0 0 bweight*cweight]
        retained_matrix = [0 1; 0 0]
        for (word, dense) in ((independent, kron(left_matrix, right_matrix)),
                              (correlated, correlated_matrix))
            expected = sum(dense[i,i] for i in axes(dense, 1)) * retained_matrix
            result = ptrace(word, (c, b); max_terms=4)
            @test domain(result) == codomain(result) == Set((a.space,))
            @test result.algebra === a
            @test operator_matrix(result, a.state) == expected
            @test operator_matrix(ptrace(ptrace(word, b), c), a.state) == expected
            @test simplify(tr(word); max_terms=4) == 0
        end
        limited = ptrace(correlated, (b,c); max_terms=1)
        @test domain(limited) == codomain(limited) == Set((a.space,))
        @test SQT.partial_trace_atom(limited) !== nothing
        @test simplify(tr(limited)) == 0
        @test_throws ArgumentError expand(independent; max_terms=3)
        @test_throws ArgumentError ptrace(correlated, (b,c); max_terms=-1)

        with_spectators = a0*a0' * c0*c0' + b1*b1' * c1*c1'
        identity_matrix = [1 0; 0 1]
        expected = 2*kron([1 0; 0 0],[1 0; 0 0]) + kron(identity_matrix,[0 0; 0 1])
        result = ptrace(with_spectators, b)
        @test domain(result) == codomain(result) == Set((a.space,c.space))
        @test operator_matrix(result, (a.state,c.state)) == expected
    end

    @testset "Trace declarations, unknowns, and divergence" begin
        a = TraceStreamingProbe(:trace_retained)
        trace_value = 3 + im
        @algebra ScopedTraceProbe HilbertSpace(:trace_declared; dimension=2) begin
            @operator M
            @trace M = trace_value
        end
        b = ScopedTraceProbe
        rebound = ScopedTraceProbe(b.space; trace_value=5-im)
        retained = a.state(0) * a.state(1)'
        for (binding, value) in ((b, 3+im), (rebound, 5-im), (b, 3+im))
            @test tr(binding.M; max_terms=0) === value
            @test ptrace(binding.M * retained, binding; max_terms=0) == value*retained
        end

        unknown = HilbertSpace(:trace_unknown_dimension)
        unknown_op = operator(identitymap(unknown))
        held = ptrace(retained * unknown_op, unknown; max_terms=0)
        @test domain(held) == codomain(held) == Set((a.space,))
        @test !isempty(domain_conditions(held))

        infinite = HilbertSpace(:trace_divergent; properties=(Property(:infinite_dimensional),))
        divergent = retained * operator(identitymap(infinite))
        @test_throws ArgumentError ptrace(divergent, infinite; max_terms=0)
        @test simplify(tr(divergent-divergent); max_terms=0) == 0

        local_basis = TraceStreamingProbe(:trace_contradiction)
        local_state = local_basis.state(0)
        projector = local_state * local_state'
        denial = Assumption(projector, Not(SQT.trace_existence(projector).property))
        @test_throws "trace existence is contradicted" ptrace(
            retained * projector, local_basis; relations=Relations(assumptions=(denial,)))
    end
end

function consumer_grouping_cases()
    @testset "Grouping and measurement consumers retain boundary order" begin
        a, b, c = map(ReferenceQubit, (:consumer_a, :consumer_b, :consumer_c))
        a0, b0, c0 = a.state(0), b.state(0), c.state(0)
        grouped = SQT.joint_word_groups((b.Z, QExpr(2), a.Z, b.X, a.X))
        @test grouped.systems == [b.space,a.space]
        @test grouped.words == [[1,4],[3,5]]
        @test grouped.scalars == [2]
        @test SQT.joint_word_groups((a.Z+b.Z, c.Z)) === nothing

        seed = c0*b0*a0
        context = SQT.perturbation_context((seed,), (), (), (), Relations(), 4)
        coefficient, words = only(SQT.perturbation_words(2*a.Z*b.X*a.X, context))
        @test coefficient === 2
        @test words == [nothing,b.X,a.Z*a.X]

        amplitude = (1+im)//2
        dense_entry = only(operator_matrix(a.Z, (a.skew,b.state), (a.state,b.state);
                                           rows=[(1,0)], cols=[(0,0)]))
        direct = simplify((amplitude * a.skew(1) * b0)' * a.Z * a0 * b0)
        @test direct == conj(amplitude)*dense_entry == (3-3im)//10
        @test simplify((amplitude * a.skew(1))' * a.Z * a0 * b0) == direct*b0
        @test_throws DimensionMismatch operator_matrix(a.Z, (c.state,b.state), (a.state,b.state))
    end
end

function trace_work_cases()
    @testset "Trace work is additive across independent sums" begin
        a = TraceStreamingProbe(:trace_work_retained)
        retained = a.state(0) * a.state(1)'
        traced = [TraceStreamingProbe(Symbol(:trace_work_, i)) for i in 1:6]
        factors = map(traced) do b
            u, v = b.state(0), b.state(1)
            u*u' + 2*v*v'
        end
        expr = retained * prod(factors)
        @variables unrelated
        for facts in (Relations(), Relations(positive=(unrelated,)))
            boundaries = SQT.validate_quantum_trace(expr, facts)
            kept = filter(boundary -> boundary.space == a.space, boundaries)
            counters = SQT.SimplificationCounters()
            context = SQT.SimplificationContext(expr.algebra, facts, Ref(1000); counters)
            result = SQT.contract_quantum_trace(expr, boundaries, kept, facts, 64;
                                               context, distribute=true)
            @test result == 3^6 * retained
            @test counters.branch_count == 2 * length(traced)
            @test 0 < counters.peak_pending_branches <= 2
        end
    end
end
