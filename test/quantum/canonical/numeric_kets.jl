using Test
using LinearAlgebra: kron
import SparseArrays
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Numerical kets from mixed assignments" begin
    @algebra NumericKetMode begin
        @operator N :hermitian
        @basis z(n ∈ 0:1) begin
            @eigen N => n
        end
    end
    @algebra NumericKetQutrit HilbertSpace(:numeric_ket_right; dimension=3) begin
        @basis z(n ∈ 0:2) begin end
    end
    q = NumericKetMode(HilbertSpace(:numeric_ket_left; dimension=2))
    r = NumericKetQutrit
    first = q.z(0) * r.z(1)
    second = q.z(1) * r.z(0)
    first_vector, second_vector = [0, 1, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0]
    @variables amplitude
    state = first + im * amplitude * second
    assignments = Dict(first => first_vector, second => second_vector, q.N => [0 0; 0 1])

    @test to_numeric(state, assignments, Dict(amplitude => 2)) == first_vector + 2im * second_vector
    @test to_numeric(sqrt(amplitude) * first, assignments, Dict(amplitude => 2.0)) ≈ sqrt(2) * first_vector
    @test to_numeric(first, assignments; scalar=3im) == 3im * first_vector
    @test to_numeric(state, assignments, Dict(amplitude => 0)) == first_vector
    @test to_numeric(first, Dict(first => first_vector)) == first_vector
    @test to_numeric(first + second, Dict(first + second => first_vector)) == first_vector
    @test iszero(to_numeric(first - first, Dict()))
    @test to_numeric(state, Dict(first => first_vector), Dict(amplitude => 0)) == first_vector
    @test_throws ArgumentError to_numeric(state, assignments)
    @test_throws ArgumentError to_numeric(state, Dict(first => first_vector), Dict(amplitude => 2))
    @test_throws DimensionMismatch to_numeric(first, Dict(first => [0, 1]))
    @test_throws ArgumentError to_numeric(first, Dict(first => first_vector); max_dims=5)
    @test_throws ArgumentError to_numeric(first, Dict(first => fill(Inf, 6)))

    reversed = r.z(1) * q.z(0)
    reversed_vector = [0, 0, 1, 0, 0, 0]
    @test to_numeric(first, Dict(reversed => reversed_vector)) == reversed_vector
    @test to_numeric(first, Dict(reversed => reversed_vector); spaces=(q, r)) == first_vector
    @test to_numeric(first, assignments; spaces=(r, q)) == reversed_vector
    local_assignments = Dict(q.z(0) => [1, 0], r.z(1) => [0, 1, 0])
    @test to_numeric(first, local_assignments) == first_vector

    extension = Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryQuantumToolboxExt)
    if extension !== nothing
        qt = extension.QT
        native_first = kron(qt.basis(2, 0), qt.basis(3, 1))
        native_second = kron(qt.basis(2, 1), qt.basis(3, 0))
        mapped = to_numeric(state, Dict(first => native_first, second => native_second),
                            Dict(amplitude => 2))
        @test qt.isket(mapped)
        @test mapped.dims == native_first.dims
        @test mapped.data == first_vector + 2im * second_vector
        reordered = to_numeric(first, Dict(first => native_first); spaces=(r, q))
        @test reordered.dims == kron(qt.basis(3, 1), qt.basis(2, 0)).dims
        @test reordered.data == reversed_vector
        @test_throws DimensionMismatch to_numeric(first, Dict(first => qt.basis(6, 1)))
    end
end

@testset "Basis state generators" begin
    @algebra GeneratedMode begin
        @basis number(n ∈ 0:1) begin end
    end
    a = GeneratedMode(HilbertSpace(:generated_left; dimension=2))
    b = GeneratedMode(HilbertSpace(:generated_right; dimension=2))
    a0, a1 = a.number(0), a.number(1)
    b0, b1 = b.number(0), b.number(1)
    @variables gain n
    calls = Tuple{Symbol,Int}[]
    left(label) = (push!(calls, (:left, label)); label == 0 ? [1, 0] : [0, 1])
    right(label) = (push!(calls, (:right, label)); label == 0 ? [0, 1] : [1, 0])
    states = Dict(a.number => left, b.number => right)

    expr = a0 * b0 + im * a0 * b1 + gain * a1 * b1
    @test to_numeric(expr, Dict(), Dict(gain => 0); states) == [im, 1, 0, 0]
    @test sort(calls) == [(:left, 0), (:right, 0), (:right, 1)]

    empty!(calls)
    @test to_numeric(a0 * b0, Dict(a0 => [0, 1]); states) == [0, 0, 0, 1]
    @test calls == [(:right, 0)]
    empty!(calls)
    @test to_numeric(a0 * b0, Dict(a0 * b0 => [1, 0, 0, 0]); states) == [1, 0, 0, 0]
    @test isempty(calls)

    @test to_numeric(a.number(n), Dict(), Dict(:n => 1); states) == [0, 1]
    @test calls == [(:left, 1)]
    empty!(calls)
    @test iszero(to_numeric(a.number(n) - a0, Dict(), Dict(n => 0); states))
    @test iszero(to_numeric(gain * a.number(n) - gain * a0, Dict(), Dict(n => 0); states))
    @test isempty(calls)
    @test_throws ArgumentError to_numeric(a0 * b0; states, max_dims=3)
    @test isempty(calls)
    @test_throws ArgumentError to_numeric(a.number(n); states)
    @test_throws ArgumentError to_numeric(a0; states=Dict(:number => left))
    @test_throws DimensionMismatch to_numeric(a0; states=_ -> [1, 0, 0])
    workspace = zeros(Int, 2)
    function make_in_place(label)
        fill!(workspace, 0)
        workspace[label + 1] = 1
        return workspace
    end
    @test to_numeric(a0 + 2a1; states=make_in_place) == [1, 2]

    @algebra GeneratedSpin HilbertSpace(:generated_spin; dimension=4) begin
        @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
    end
    @algebra GeneratedNamed HilbertSpace(:generated_named; dimension=2) begin
        @basis tagged(label ∈ (:ground, :excited)) begin end
    end
    jm_calls = Tuple[]
    make_jm(j, m) = (push!(jm_calls, (j, m)); [0, 0, 1, 0])
    make_named(label) = label === :excited ? [0, 1] : [1, 0]
    @test to_numeric(GeneratedSpin.jm(1, -1); states=make_jm) == [0, 0, 1, 0]
    @test jm_calls == [(1, -1)]
    named = GeneratedNamed.tagged(:excited)
    @test to_numeric(named; states=Dict(GeneratedNamed.tagged => make_named)) == [0, 1]

    extension = Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryQuantumToolboxExt)
    if extension !== nothing
        qt = extension.QT
        native = to_numeric(a0 * b1; states=i -> qt.basis(2, i))
        @test qt.isket(native)
        @test native.dims == kron(qt.basis(2, 0), qt.basis(2, 1)).dims
        @test native.data == [0, 1, 0, 0]
    end
end

@testset "Enumerated ket coordinates" begin
    @algebra CoordinateSpin begin
        @basis jm(j ∈ 0:1, m ∈ -j:j) begin end
        @basis alternate(n ∈ 0:3) begin end
    end
    @algebra CoordinateNamed begin
        @basis tag(label ∈ (:g, :e)) begin end
    end
    q = CoordinateSpin(HilbertSpace(:coordinate_spin; dimension=4))
    r = CoordinateNamed(HilbertSpace(:coordinate_named; dimension=2))
    @variables unresolved gain n
    retained = r.tag(:e) * q.jm(1, -1)
    other = q.jm(0, 0) * r.tag(:g)
    dropped = q.jm(1, 1) * r.tag(:e)
    state = im * gain * retained + 2 * other + unresolved * dropped
    states = (q.jm, r.tag)
    labels = ([(1, -1), (0, 0)], [:g, :e])
    point = Dict(gain => 3f0)
    data = to_numeric(state, Dict(), point; states, labels, spaces=(q, r))
    @test data == ComplexF32[0, 3im, 2, 0]
    @test eltype(data) === ComplexF32
    sparse_data = to_numeric(state, Dict(), point; states, labels, storage=:sparse)
    @test sparse_data isa SparseArrays.SparseVector
    @test sparse_data == data
    zero_data = to_numeric(gain * retained, Dict(), Dict(gain => 0f0); states, labels, storage=:sparse)
    @test SparseArrays.nnz(zero_data) == 0
    @test to_numeric(state, Dict(), point; states=reverse(states), labels=reverse(labels)) ==
        [0, 2, 3im, 0]
    @test to_numeric(state, Dict(), point; states,
                     labels=[((0, 0), :g), ((1, -1), :e)]) == [2, 3im]
    @test to_numeric(gain * q.jm(1, n), Dict(), Dict(gain => 4, n => -1);
                     states=q.jm, labels=[(0, 0), (1, -1)]) == [0, 4]
    @test to_numeric(unresolved * dropped; states, labels) == zeros(4)
    @test to_numeric(retained; states, labels, scalar=2im) == [0, 2im, 0, 0]
    unused = CoordinateNamed(HilbertSpace(:unused_coordinate; dimension=2))
    @test to_numeric(retained, Dict(unused.tag(:g) => [1, 0]); states, labels) == [0, 1, 0, 0]
    @test_throws ArgumentError to_numeric(state, Dict(), point; states, labels, max_dims=3)
    @test_throws ArgumentError to_numeric(state, Dict(), point; states, labels, spaces=(r, q))
    @test_throws ArgumentError to_numeric(q.alternate(0) * r.tag(:g); states, labels)
    @test_throws ArgumentError to_numeric(state; states, labels)
    @test_throws DimensionMismatch to_numeric(retained, Dict(retained => ones(8)); states, labels)
    @test to_numeric(retained, Dict(retained => [1, 2, 3, 4]); states, labels, spaces=(q, r)) ==
        [1, 3, 2, 4]
    @test to_numeric(dropped + other, Dict(q.jm(1, 1) => [3, 0]); states, labels) ==
        [0, 3, 1, 0]
    symbolic = q.jm(1, n) * r.tag(:e)
    @test to_numeric(symbolic, Dict(retained => [0, 1, 0, 0]), Dict(n => -1); states, labels) ==
        [0, 0, 1, 0]
    joint_labels = [((0, 0), :g), ((1, -1), :e)]
    @test to_numeric(dropped + other, Dict(dropped => [0, 4]); states, labels=joint_labels) == [1, 4]
    @test_throws ArgumentError to_numeric(other, Dict(q.jm(0, 0) => [1, 0]); states, labels=joint_labels)
    extension = Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryQuantumToolboxExt)
    if extension !== nothing
        qt = extension.QT
        override = kron(qt.basis(2, 0), qt.basis(2, 0))
        native = to_numeric(dropped + other, Dict(dropped => override); states, labels)
        @test qt.isket(native)
        @test native.dims == override.dims
        @test native.data == [1, 0, 1, 0]
    end
end

@testset "Numerical generators project before resolving weights" begin
    @algebra NumericProjection begin
        @basis number(n ∈ ℕ₀) begin end
    end
    q = NumericProjection(:numeric_projection)
    @variables unresolved gain
    states = Dict(q.number => (n -> n == 2 ? zeros(ComplexF32, 2) :
                                           [ComplexF32(n == 0), ComplexF32(n == 1)]))
    @test to_numeric(q.number(0) + unresolved * q.number(2); states) == ComplexF32[1, 0]
    @test to_numeric(unresolved * q.number(2); states) == zeros(ComplexF32, 2)
    @test_throws ArgumentError to_numeric(unresolved * q.number(1); states)
    @test to_numeric(q.number(0) + (gain - 1) * q.number(1), Dict(q.number(0) => [1, 0, 0]),
                     Dict(gain => 1); states=Dict()) == [1, 0, 0]
end

@testset "Ket scalar reuse stays within a parameter point and precision" begin
    @algebra NumericReuse begin
        @basis number(n ∈ 0:1) begin end
    end
    q = NumericReuse(HilbertSpace(:numeric_reuse; dimension=2))
    @variables x y
    shared = sqrt(x) / (1 + y^2)
    ket0, ket1 = q.number(0), q.number(1)
    state = (shared^2 + shared) * ket0 + im * (shared^3 - shared) * ket1
    coefficients_by_ket = coefficients(state)
    for T in (Float32, Float64, BigFloat), point in ((2, 3), (5, 2))
        bindings = Dict(x => T(point[1]), y => T(point[2]))
        expected = [SymbolicQuantumTheory.numeric_ket_weight(coefficients_by_ket[ket], bindings, T)
                    for ket in (ket0, ket1)]
        direct = to_numeric(state, Dict(), bindings; states=q.number, labels=0:1)
        generated = to_numeric(state, Dict(), bindings; states=n -> [n == 0, n == 1])
        @test eltype(direct) === Complex{T}
        @test isequal(direct, expected)
        expected_generated = expected[1] * [true, false] + expected[2] * [false, true]
        @test isequal(generated, expected_generated)
    end
end
