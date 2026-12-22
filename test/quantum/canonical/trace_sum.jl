using LinearAlgebra: tr

@testset "Trace sums over declared and abstract bases" begin
    @test :trace_sum ∉ names(SymbolicQuantumTheory)
    @algebra TraceSumLevels HilbertSpace(:trace_sum_levels; dimension=4) begin
        @hermitian N B
        @basis first_basis(k ∈ 0:3) begin
        end
        @basis angular(j ∈ 0:1, m ∈ -j:j) begin
            @eigen N => j
            @eigen B => m + 1
        end
    end
    a, b = TraceSumLevels(:a), TraceSumLevels(:b)
    held = tr(a.N)
    @test held isa SymbolicQuantumTheory.BoundQuantumSum
    @test held.names == (:j, :m)
    @test held.summand(1, 0) == a.angular(1, 0)' * a.N * a.angular(1, 0)
    @test isequal(simplify(held.summand(held.indices...)), first(held.indices))
    @test simplify(expand(held)) == 3
    @test simplify(expand(rename_index(held, :m => :projection))) == 3
    @test_throws ArgumentError expand(held; max_terms=3)
    @test occursin(raw"\sum", repr(MIME"text/latex"(), held))

    ordered = tr(a.N * a.B)
    @test simplify(ordered.summand(1, 1)) == 2
    @test simplify(expand(ordered)) == 3
    joint = tr(a.N * b.B)
    @test length(joint.names) == 4
    @test allunique(joint.names)
    @test simplify(expand(joint)) == 12
    @test_throws ArgumentError expand(joint; max_terms=15)

    @algebra IncompatibleTraceBasis HilbertSpace(:invalid_trace_basis; dimension=3) begin
        @hermitian N
        @basis angular(j ∈ 0:1, m ∈ -j:j) begin
            @eigen N => j
        end
    end
    @test_throws ArgumentError expand(tr(IncompatibleTraceBasis.N))

    @algebra TraceSumInfinite begin
        @hermitian N
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
        end
    end
    infinite = tr(TraceSumInfinite.N)
    @test infinite.domains == (ℤ,)
    @test expand(infinite) === infinite
    @test isequal(simplify(infinite.summand(infinite.indices...)), only(infinite.indices))

    @algebra IncompleteTraceFamily begin
        @hermitian N
        @eigenfamily partial(n ∈ 0:1) begin
            @orthonormal
            @eigen N => n
        end
    end
    H = HilbertSpace(:abstract_trace_sum)
    A = operator(:A, H)
    for abstract_sum in (tr(A), tr(IncompleteTraceFamily.N))
        @test expand(abstract_sum) === abstract_sum
        @test quantum_role(abstract_sum.summand(abstract_sum.indices...)) === :scalar
        basis = only(abstract_sum.summand.bases)
        state = basis(only(abstract_sum.indices))
        @test satisfies(state, Normalized())
        @test simplify(state' * state) == 1
        @test occursin(raw"\mathcal{I}", repr(MIME"text/latex"(), abstract_sum))
        @test occursin(raw"\lvert", repr(MIME"text/latex"(), abstract_sum))
    end
    @test_throws DimensionMismatch tr(ket(:ψ, H))

    symbolic_domain = sum(i -> 2i, :i, :I)
    @test expand(symbolic_domain) === symbolic_domain
    @test occursin(raw"\in\,\mathrm{I}", repr(MIME"text/latex"(), symbolic_domain))
    spectrum_domain = sum(e -> e^2, :e, Spec(A))
    @test expand(spectrum_domain) === spectrum_domain
    @test occursin("Spec", repr(MIME"text/latex"(), spectrum_domain))
end
