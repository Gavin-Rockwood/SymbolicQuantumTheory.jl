function scoped_cases()
    @testset "Rebuilt sum equality compares only its changed slot" begin
        a, b, c = map(ReferenceQubit, (:equality_first, :equality_second, :equality_third))
        before = a.X * a.Z + b.X + c.Z
        replaced = a.Z * a.X + b.X + c.Z
        reordered = a.X * a.Z + c.Z + b.X
        relocated = b.Z * b.X + b.X + c.Z
        counts = SQT.SimplificationCounters()
        @test !SQT.unchanged_rebuilt_sum(before, replaced, 1, counts)
        @test counts.sum_child_equality_reuses == 1
        @test SQT.unchanged_rebuilt_sum(before, reordered, 2, counts)
        @test !SQT.unchanged_rebuilt_sum(before, relocated, 1, counts)
        @test counts.sum_child_equality_reuses == 1
    end

    @testset "Rebuilt sums preserve shared and unshared scalar guards" begin
        a, b = map(ReferenceQubit, (:guard_first, :guard_second))
        @variables x y
        ax = guarded_divide(1, x) * a.X
        bx = guarded_divide(1, x) * b.X
        by = guarded_divide(1, y) * b.Z
        ay = guarded_divide(1, y) * a.Z
        facts = Relations()
        counts = SQT.SimplificationCounters()
        cache = (; entries=Dict{SQT.JointReductionKey,Tuple}(), counters=counts)
        cases = (
            (a.X + bx, a.X + a.Z, true),    # Flattening with no changed guard.
            (ax + bx, a.X, true),           # A sibling retains the guard.
            (ax + b.X, a.X, false),         # Removing this guard changes the sum.
            (ax + bx, ay, false),           # The new guard is unshared.
            (ax + bx + by, ay, true),       # Both changed guards survive elsewhere.
            (ax + by, a.X + ay, false),     # The old guard is lost on flattening.
        )
        for (before, child, expected) in cases
            after = SQT.rebuild_ordering_correction(before, child, 1, false)
            reference = Set(SQT.formal_operator_conditions(before, facts)) ==
                        Set(SQT.formal_operator_conditions(after, facts))
            @test SQT.same_rebuilt_sum_conditions(before, child, 1, facts, cache) === reference === expected
        end
        @test counts.sum_condition_reuses == 1

        admitted = Relations(positive=(x,))
        admitted_cache = (; entries=Dict{SQT.JointReductionKey,Tuple}(), counters=nothing)
        @test SQT.same_rebuilt_sum_conditions(ax + b.X, a.X, 1, admitted, admitted_cache)
    end

    @testset "Unrelated facts preserve contraction work" begin
        a, b = map(ReferenceQubit, (:scope_first, :scope_second))
        a0, a1, b0, b1 = a.state(0), a.state(1), b.state(0), b.state(1)
        word = (a0*b0)' * (a0+a1) * (b0+b1)
        @variables positive_symbol x y
        baseline = SQT.SimplificationCounters()
        @test observed_simplification(word; counters=baseline) === 1
        @test baseline.branch_count > 0
        for facts in (Relations(positive=(positive_symbol,)),
                      Relations(equations=(Equation(x, y),)))
            scoped = SQT.SimplificationCounters()
            @test observed_simplification(word, facts; counters=scoped) === 1
            @test scoped.branch_count == baseline.branch_count
            @test scoped.peak_pending_branches == baseline.peak_pending_branches
            @test scoped.logical_cost == baseline.logical_cost
        end
    end

    @testset "Local overlap evidence and guarded zeros" begin
        a, b = map(ReferenceQubit, (:scope_overlap, :scope_spectator))
        a0, a1, b0, b1 = a.state(0), a.state(1), b.state(0), b.state(1)
        # The caller's overlap equation takes precedence over the default basis pairing.
        overlap = a0' * a1
        joint = (a0*b0)' * a1 * (b0+b1)
        @test simplify(joint) === 0
        declared = Relations(equations=(Equation(overlap, QExpr(1//3)),))
        @test simplify(overlap, declared) === 1//3
        @test simplify(joint, declared) === 1//3
        @test simplify(a0' * a.skew(1) * b0' * b0) === 3//5
        @test simplify(joint) === 0

        @variables denominator unrelated
        condition = Assumption(denominator, Nonzero())
        guarded = guarded_divide(1, denominator) * overlap
        @test condition in domain_conditions(simplify(guarded))
        @test condition in domain_conditions(simplify(guarded, Relations(positive=(unrelated,))))
        admitted = Relations(assumptions=(condition,))
        @test simplify(guarded, admitted) === 0
        guarded_branch = a0' * (a0 + guarded_divide(1, denominator)*a1)
        @test condition in domain_conditions(simplify(guarded_branch))
        @test simplify(guarded_branch, admitted) === 1
        typed = simplify(b0 * guarded, admitted)
        @test typed == simplify(0 * b0)
        @test codomain(typed) == Set((b.space,))
    end

    @testset "Conditional actions and indexed families" begin
        H = HilbertSpace(:scope_action; dimension=2)
        A, v, w = operator(:A, H), ket(:v, H), ket(:w, H)
        premise = Assumption(generate_map(A), Property(:enabled))
        action = RewriteRule(A * v, w; premises=(premise,))
        algebra = QAlgebra(H; actions=(action,))
        A, v, w = map(term -> SQT.bind_algebra(term, algebra), (A, v, w))
        b = ReferenceQubit(:scope_action_spectator)
        b0, b1 = b.state(0), b.state(1)
        combined = A * b.X * v * b0
        @test simplify(combined) == A * v * b1
        admitted = Relations(assumptions=(premise,))
        @test simplify(A * v, admitted; max_steps=1) == w
        @test_throws ArgumentError simplify(A * v, admitted; max_steps=0)
        @test simplify(combined, admitted) == w * b1

        @algebra IndexedShift begin
            @operator S(t)
            @adjoints S(t) => S(-t)
            @basis state(n ∈ ℤ) begin
                @action S(t) => state(n+t)
            end
        end
        @variables i j
        s = IndexedShift
        @test simplify(s.S(2)' * s.state(3)) == s.state(1)
        @test simplify(s.state(i)' * s.S(1) * s.state(j)) == delta(i,j+1)
        index_facts = Relations(equations=(Equation(i,j+1),))
        @test simplify((s.state(i)*b0)' * s.S(1) * (s.state(j)*b0), index_facts) === 1
    end

    @testset "Family patterns resolve their indices in the caller's scope" begin
        @algebra ScopedPatterns begin
            @operator F(t)
            @operator G(t)
            @operator K(t)
            @operator E(p, q)
            @products begin
                F(0) * G(t) => K(t)
                E(p, t) * E(t, q) => E(p, q)
            end
        end
        @variables x y
        fixed = ScopedPatterns.F(x) * ScopedPatterns.G(4)
        repeated = ScopedPatterns.E(1, x) * ScopedPatterns.E(y, 3)
        fixed_facts = Relations(equations=(Equation(x, x-x),))
        repeated_facts = Relations(equations=(Equation(x, y),))
        @test simplify(fixed) == fixed
        @test simplify(repeated) == repeated
        @test simplify(fixed, fixed_facts) == ScopedPatterns.K(4)
        @test simplify(repeated, repeated_facts) == ScopedPatterns.E(1, 3)
        @test simplify(fixed, repeated_facts) == fixed
        @test simplify(repeated, fixed_facts) == repeated
        @test simplify(fixed) == fixed
        @test simplify(repeated) == repeated
    end

    @testset "Degeneracy leaves unknown overlaps and partial coverage leaves a projection" begin
        @algebra ScopeSpectrum HilbertSpace(:scope_spectrum; dimension=3) begin
            @hermitian H
            @basis state(n ∈ 0:2) begin
                @eigen H => 2
            end
            @eigenfamily degenerate(n ∈ 0:1) begin
                @eigen H => 2
            end
        end
        model = ScopeSpectrum
        v, w = model.degenerate(0), model.degenerate(1)
        b = ReferenceQubit(:degenerate_spectator)
        b0 = b.state(0)
        @test eigenvalue(model.H, v) === 2
        @test simplify(model.H * v * b0) == 2 * v * b0
        overlap = (v*b0)' * (w*b0)
        @test !(simplify(overlap) isa Number)
        facts = Relations(equations=(Equation(v' * w, QExpr(1//2)),))
        @test simplify(overlap, facts) === 1//2

        complete = resolution(model.state)
        partial = resolution(model.state; labels=0:1)
        identity_op = operator(identitymap(model.space))
        @test simplify(complete) == identity_op
        @test operator_matrix(simplify(partial), model.state) == [1 0 0; 0 1 0; 0 0 0]
    end
end
