using Symbolics: @variables

struct UnreadableSumAxis <: AbstractVector{Int} end
Base.size(::UnreadableSumAxis) = (typemax(Int),)
Base.getindex(::UnreadableSumAxis, ::Int) = error("an empty product must not read its other axis")

@testset "Symbolic sum binders and ordinary Julia reductions" begin
    @test sum([1, 2, 3]) == 6
    @test sum(x -> x^2, [1, 2, 3]) == 14
    @test sum(x^2 for x in 1:3) == 14

    evaluated = Int[]
    held = sum(:i, 1:3) do i
        push!(evaluated, i)
        i
    end
    @test isempty(evaluated)
    @test held isa SymbolicQuantumTheory.BoundQuantumSum
    @test simplify(expand(held)) == 6
    @test evaluated == [1, 2, 3]

    A = operator(:A, HilbertSpace(:symbolic_spectrum))
    spectrum = Spec(A)
    spectral_sum = sum(:λ, spectrum) do λ
        λ
    end
    @test spectral_sum isa SymbolicQuantumTheory.BoundQuantumSum
    @test spectral_sum.domains == (spectrum,)
    @test expand(spectral_sum) === spectral_sum
    @test occursin(raw"\operatorname{Spec}", repr(MIME"text/latex"(), spectral_sum))

    abstract_sum = sum(:i, :I) do i
        i^2
    end
    @test expand(abstract_sum) === abstract_sum
    @test occursin(raw"\in\,\mathrm{I}", repr(MIME"text/latex"(), abstract_sum))
end

@testset "Expression-first sums bind the chosen symbolic indices" begin
    @variables i j k m w
    @algebra ExpressionSumQubit begin
        @basis z(n ∈ 0:1) begin end
        @basis x(n ∈ 0:1) begin end
    end
    a, b = ExpressionSumQubit(:sum_a), ExpressionSumQubit(:sum_b)
    z = a.z
    labels = 0:1

    held = sum(z(i)' * z(j), i, labels)
    @test held isa SymbolicQuantumTheory.BoundQuantumSum
    @test free_indices(held) == Set((j,))
    @test expand(held) == z(0)' * z(j) + z(1)' * z(j)
    evidence = extend(Relations(), Assumption(j, IndexMembership(labels)))
    @test simplify(held, evidence) === 1
    @test simplify(sum(i * z(i)' * z(1), i, labels)) === 1
    @test isequal(simplify(sum(i * z(i)' * z(j), i, labels), evidence), j)
    @test simplify(sum(delta(i, j), i, labels), evidence) === 1
    @test simplify(expand(sum(i^2, i, 0:3))) == 14
    @test_throws ArgumentError sum(z(i), (i, i), (labels, labels))
    @test_throws ArgumentError sum(z(i), i + 1, labels)
    remaining_delta = substitute(sum(delta(i, j), i, (0,)), Dict(j => k))
    @test free_indices(remaining_delta) == Set((k,))
    @test simplify(expand(remaining_delta)) == delta(0, k)

    unknown = sum(i * z(i)' * z(j), i, :I)
    @test expand(unknown) === unknown
    @test free_indices(unknown) == Set((j,))
    @test occursin(raw"\in\,\mathrm{I}", repr(MIME"text/latex"(), unknown))

    separate = sum(a.z(i) * b.x(j), (i, j), (labels, labels))
    @test isempty(free_indices(separate))
    @test expand(separate) ==
          a.z(0) * b.x(0) + a.z(0) * b.x(1) + a.z(1) * b.x(0) + a.z(1) * b.x(1)
    tied = sum(a.z(i) * b.x(i), i, labels)
    @test expand(tied) == a.z(0) * b.x(0) + a.z(1) * b.x(1)
    @test simplify(sum(a.z(i)' * a.x(1), i, labels)) isa SymbolicQuantumTheory.BoundQuantumSum

    @algebra ExpressionSumAngular begin
        @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
    end
    @algebra ExpressionSumLattice begin
        @basis state(j ∈ ℤ, m ∈ ℤ) begin end
    end
    jm, state = ExpressionSumAngular.jm, ExpressionSumLattice.state
    dependent = sum(jm(j, m), (j, m), (0:1, j -> -j:j))
    @test expand(dependent) == jm(0, 0) + jm(1, -1) + jm(1, 0) + jm(1, 1)
    @test_throws ArgumentError expand(dependent; max_terms=3)
    @test simplify(sum(state(j, m)' * state(k, 2), m, ℤ)) == delta(j, k)
    @test simplify(sum(state(j, m)' * state(k, j + m), m, ℤ)) isa SymbolicQuantumTheory.BoundQuantumSum

    shifted = sum(w * state(i + j, 0), i, labels)
    capture_safe = substitute(shifted, Dict(j => i, w => 2))
    @test free_indices(capture_safe) == Set((i,))
    @test expand(capture_safe) == 2 * state(i, 0) + 2 * state(i + 1, 0)
    @test expand(rename_index(shifted, :i => :j)) == expand(shifted)
    first_slot = substitute(sum(state(i, j), i, labels), Dict(j => i))
    second_slot = substitute(sum(state(j, i), i, labels), Dict(j => i))
    @test free_indices(first_slot) == free_indices(second_slot) == Set((i,))
    @test expand(first_slot) == state(0, i) + state(1, i)
    @test expand(second_slot) == state(i, 0) + state(i, 1)
end

@testset "Symbolic sum contraction and free indices" begin
    @variables j k w
    @algebra IndexedSumLevels begin
        @basis level(n ∈ ℤ) begin end
        @basis other(n ∈ ℤ) begin end
    end
    (; level, other) = IndexedSumLevels
    visited = Ref(0)
    overlap = sum(:i, ℤ) do i
        visited[] += 1
        level(i)' * level(12)
    end
    @test visited[] == 0
    @test simplify(overlap) == 1
    @test visited[] == 1
    @test simplify(sum(i -> level(12)' * level(i), :i, ℤ)) == 1
    @test simplify(sum(i -> i * level(i)' * level(12), :i, ℤ)) == 12
    @test simplify(sum(i -> level(i)' * level(12), :i, 0:10)) == 0
    @test simplify(sum(i -> level(i)' * other(12), :i, 0:20)) isa SymbolicQuantumTheory.BoundQuantumSum
    @test simplify(sum(i -> level(i)' * level(12), :i, (0, 12, 12))) isa SymbolicQuantumTheory.BoundQuantumSum

    axis = 0:20
    symbolic = sum(i -> level(i)' * level(j), :i, axis)
    @test free_indices(symbolic) == Set((j,))
    @test simplify(symbolic) isa SymbolicQuantumTheory.BoundQuantumSum
    evidence = extend(Relations(), Assumption(j, IndexMembership(axis)))
    @test simplify(symbolic, evidence) == 1
    excluded = extend(Relations(), Assumption(j, Not(IndexMembership(axis))))
    @test simplify(symbolic, excluded) == 0
    @test free_indices(level(j + k)) == Set((j, k))
    @test free_indices(tr(level(j) * level(k)')) == Set((j, k))
    @test free_indices(delta(j, k)) == Set((j, k))
    @test simplify(sum(i -> delta(i, 17), :i, axis)) == 1
    @test simplify(sum(i -> delta(i, 21), :i, axis)) == 0
    @test simplify(sum(i -> delta(i, j), :i, axis), evidence) == 1
    @test simplify(sum(i -> i * delta(i, 17), :i, axis)) == 17
    @test simplify(sum(i -> i * QExpr(delta(i, 17)), :i, axis)) == 17
    joint_delta = sum((:i, :l), (0:3, i -> -i:i)) do i, l
        delta((i, l), (2, -1))
    end
    @test simplify(joint_delta) == 1

    # Symbolic domain endpoints and basis labels are indices, while weights are scalars.
    domain = SymbolicQuantumTheory.FamilyRange(0, 1, k)
    weighted = sum(i -> w * level(i + j), :i, domain)
    @test free_indices(weighted) == Set((j, k))
    @test free_indices(rename_index(weighted, :i => :j)) == Set((j, k))
    @test isempty(free_indices(substitute(weighted, Dict(j => 0, k => 2))))
end

@testset "Bound sums expand finite domains in label order" begin
    @algebra SumLevels begin
        @basis level(n ∈ 0:2) begin end
    end
    level = SumLevels.level
    held = sum(:n, 0:2) do n
        (n + 2) * level(n)
    end
    expanded = expand(held)
    @test expanded == 2 * level(0) + 3 * level(1) + 4 * level(2)
    @test expanded.algebra === SumLevels
    @test expand(held; max_terms=3) == expanded
    @test_throws ArgumentError expand(held; max_terms=2)
    @test_throws ArgumentError expand(held; max_terms=0)
    latex = repr(MIME"text/latex"(), held)
    @test occursin(raw"\in\,0:2", latex)
    @test occursin(r"^\$\$[^$]+\$\$$", latex)
    empty = expand(sum(level, :n, 1:0); max_terms=0)
    @test ket_vector(empty) == zero(SumLevels.space)
    @variables free_label
    unknown_label = sum(n -> level(n + free_label), :n, 0:0)
    @test expand(substitute(unknown_label, Dict(free_label => 2))) == level(2)
    @test_throws ArgumentError expand(substitute(unknown_label, Dict(free_label => 3)))

    @algebra SumAngular begin
        @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
    end
    jm = SumAngular.jm
    dependent = sum((j, m) -> jm(j, m), (:j, :m), (0:1, j -> -j:j))
    @test expand(dependent) == jm(0, 0) + jm(1, -1) + jm(1, 0) + jm(1, 1)
    @test_throws ArgumentError expand(dependent; max_terms=3)
    empty_product = sum(jm, (:j, :m), (UnreadableSumAxis(), 1:0))
    @test ket_vector(expand(empty_product; max_terms=0)) == zero(SumAngular.space)
    renamed = rename_index(dependent, :j => :l)
    @test expand(renamed) == expand(dependent)
    resolved = resolution(jm; trace=true)
    @test resolved.kind === :identity
    @test resolved.basis === jm
    @test resolved.labels == ((0, 0), (1, -1), (1, 0), (1, 1))
    @test resolved.expression == expand(sum((j, m) -> jm(j, m) * jm(j, m)',
                                                  (:j, :m), (0:1, j -> -j:j)))
    empty_projection = resolution(jm; labels=(UnreadableSumAxis(), 1:0),
                                  trace=true, max_terms=0)
    @test empty_projection.kind === :projector
    @test empty_projection.labels == ()
    @test operator_matrix(empty_projection.expression, jm; labels=[(0, 0)]) == zeros(Int, 1, 1)
end

@testset "Renaming and substitution preserve free indices" begin
    @variables n m w upper
    @algebra SumCharge begin
        @basis charge(k ∈ ℤ) begin end
    end
    charge = SumCharge.charge

    held = sum(k -> w * charge(k + n), :n, 0:1)
    @test expand(substitute(held, Dict(n => 2, w => 3))) ==
          3 * charge(2) + 3 * charge(3)
    @test expand(substitute(held, Dict(n => m, w => 2))) ==
          2 * charge(m) + 2 * charge(m + 1)
    @test expand(rename_index(held, :n => :w)) == expand(held)

    collision = sum(k -> w * charge(k), :n, 1:2)
    @test expand(substitute(collision, Dict(w => n))) ==
          n * charge(1) + n * charge(2)
    @test expand(collision) == w * charge(1) + w * charge(2)

    unknown_size = sum(charge, :k, SymbolicQuantumTheory.FamilyRange(0, 1, upper))
    @test expand(unknown_size) === unknown_size
    @test expand(substitute(unknown_size, Dict(upper => 1))) == charge(0) + charge(1)
    symbolic_labels = sum((j, k) -> charge(10j + k), (:j, :k), ([m, m + 1], j -> 0:j))
    @test expand(substitute(symbolic_labels, Dict(m => 1))) ==
          charge(10) + charge(11) + charge(20) + charge(21) + charge(22)

    infinite = sum(k -> (w + k) * charge(k), :k, ℤ)
    @test expand(infinite; max_terms=1) === infinite
    renamed_infinite = rename_index(infinite, :k => :t)
    @test expand(renamed_infinite; max_terms=1) === renamed_infinite
    @test occursin(raw"\sum", repr(MIME"text/latex"(), renamed_infinite))
    called = Int[]
    lazy = sum(:k, 0:1) do k
        push!(called, k)
        charge(k)
    end
    @test isempty(called)
    @test expand(lazy) == charge(0) + charge(1)
    @test called == [0, 1]
    huge = sum(charge, :k, 0:1_000_000)
    @test_throws ArgumentError expand(huge; max_terms=4)
end

@testset "Finite, partial, and formal resolutions use basis evidence" begin
    @algebra ResolutionQubit begin
        @operator X Z
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
            @eigen Z => 1 - 2n
        end
        @basis x(n ∈ 0:1) begin end
    end
    (; X, Z, z, x) = ResolutionQubit
    full = resolution(z; trace=true)
    @test full.kind === :identity
    @test full.basis === z
    @test full.labels == (0, 1)
    @test full.expression == resolution(z) == z(0) * z(0)' + z(1) * z(1)'
    @test full.expression.algebra === ResolutionQubit
    @test operator_matrix(full.expression, z) == [1 0; 0 1]
    @test operator_matrix(X * full.expression * Z, z) == [0 -1; 1 0]
    @test operator_matrix(X * full.expression * Z, z) == operator_matrix(X * Z, z)
    @test_throws ArgumentError resolution(z; max_terms=1)

    partial = resolution(z; labels=[1], trace=true)
    @test partial.kind === :projector
    @test partial.basis === z
    @test partial.labels == (1,)
    @test partial.expression == z(1) * z(1)'
    @test satisfies(partial.expression, OrthogonalProjection())
    @test operator_matrix(partial.expression * partial.expression, z) == [0 0; 0 1]
    reordered = resolution(z; labels=[1, 0], trace=true)
    @test reordered.kind === :projector
    @test reordered.labels == (1, 0)
    @test reordered.expression == z(1) * z(1)' + z(0) * z(0)'
    @test satisfies(reordered.expression, OrthogonalProjection())
    @test !satisfies(partial.expression + partial.expression, OrthogonalProjection())
    @test !satisfies(partial.expression + x(0) * x(0)', OrthogonalProjection())
    @variables unresolved_label
    symbolic = z(unresolved_label)
    @test !satisfies(partial.expression + symbolic * symbolic', OrthogonalProjection())
    empty = resolution(z; labels=(), trace=true, max_terms=0)
    @test empty.kind === :projector
    @test empty.labels == ()
    @test operator_matrix(empty.expression, z) == zeros(Int, 2, 2)
    @test_throws ArgumentError resolution(z; labels=0:1, max_terms=1)
    @test_throws ArgumentError resolution(z; labels=[0, 0])
    @test_throws ArgumentError resolution(z; labels=[2])

    @algebra ResolutionCharge begin
        @basis charge(n ∈ ℤ) begin end
    end
    charge = ResolutionCharge.charge
    formal = resolution(charge; trace=true, max_terms=1)
    @test formal.kind === :formal
    @test formal.basis === charge
    @test formal.labels === nothing
    @test expand(formal.expression; max_terms=1) === formal.expression
    @test_throws ArgumentError resolution(charge; labels=Iterators.countfrom(0))
    @test_throws ArgumentError resolution(charge; labels=-1_000_000:1_000_000, max_terms=4)
    @test_throws ArgumentError resolution(charge; labels=typemin(Int):typemax(Int), max_terms=4)
    cutoff = resolution(charge; labels=[1, -1], trace=true)
    @test cutoff.kind === :projector
    @test cutoff.labels == (1, -1)
    @test operator_matrix(cutoff.expression, charge; labels=-1:1) ==
          [1 0 0; 0 0 0; 0 0 1]

    H = ResolutionQubit.space
    ordinary = StateFamily(:unverified_resolution, H, 0:1)
    orthonormal = StateFamily(:partial_resolution, H, 0:1; orthonormal=true)
    @test_throws ArgumentError resolution(ordinary)
    @test_throws ArgumentError resolution(ordinary; labels=[0])
    @test_throws ArgumentError resolution(orthonormal)
    @test resolution(orthonormal; labels=0:1, trace=true).kind === :projector
end

include("indexed_sums.jl")
