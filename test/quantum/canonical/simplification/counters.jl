function observed_simplification(expr, facts=Relations(); max_steps=1000,
                                 counters=SQT.SimplificationCounters())
    return SQT.simplify_quantum_scheduled(expr, expr.algebra, facts, max_steps; counters)
end

function counter_cases()
    @testset "Rejected and nested proposals" begin
        q = ReferenceQubit(:counter_validation)
        before, replacement = q.X * q.state(0), q.state(1)
        counters = SQT.SimplificationCounters()
        remaining = Ref(3)
        ctx = SQT.SimplificationContext(q, Relations(), remaining; counters)
        rejected = SQT.propose_simplification(ctx, before, :test_action) do scratch
            scratch[] -= 2
            q.Z
        end
        @test rejected === nothing
        @test remaining[] == 3
        @test counters.proposals == 1
        @test counters.accepted_edits == counters.logical_cost == 0

        accepted = SQT.propose_simplification(ctx, before, :test_action; cost=0) do scratch
            scratch[] -= 2
            replacement
        end
        @test remaining[] == 3
        @test SQT.commit_simplification!(ctx, accepted) == replacement
        @test remaining[] == 1
        @test counters.logical_cost == 2
        @test counters.accepted_edits == 1
        @test_throws ArgumentError SQT.commit_simplification!(ctx, accepted)
        @test remaining[] == 1
        @test counters.logical_cost == 2
        @test counters.accepted_edits == 1
    end

    @testset "Repeated local work preserves budget and sibling independence" begin
        a, b = ReferenceQubit(:counter_left), ReferenceQubit(:counter_right)
        v, w = a.state(0), a.state(1)
        e = a.X*v*b.state(0) + a.X*v*b.state(1)
        expected = w*b.state(0) + w*b.state(1)
        counters = SQT.SimplificationCounters()
        @test observed_simplification(e; max_steps=6, counters) == expected
        @test counters.logical_cost == 6
        @test counters.visited_nodes > 0
        @test counters.proposals >= counters.accepted_edits > 0
        @test_throws ArgumentError observed_simplification(e; max_steps=5)

        # A repetition between siblings does not close an ancestor rewrite chain.
        repeated = cos(a.Z) * a.X * a.X + sin(a.Z) * a.X * a.X
        @test observed_simplification(repeated) == cos(a.Z) + sin(a.Z)
        b0, b1 = b.state(0), b.state(1)
        projector = (v*b0)' * a.Z
        shared, distinct = projector * (v*b0 + v*b1), projector * (v*b0 + w*b1)
        shared_counts, distinct_counts = SQT.SimplificationCounters(), SQT.SimplificationCounters()
        @test observed_simplification(shared; counters=shared_counts) === 1
        @test observed_simplification(distinct; counters=distinct_counts) === 1
        @test shared_counts.cache_hits > distinct_counts.cache_hits
        @test shared_counts.logical_cost == distinct_counts.logical_cost
        @test 0 < shared_counts.peak_pending_branches <= shared_counts.branch_count
    end
end
