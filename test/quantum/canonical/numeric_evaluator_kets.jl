using Test
using LinearAlgebra: kron
using Symbolics: @variables
using SymbolicQuantumTheory
import SparseArrays

@testset "Reusable numerical ket coordinates" begin
    @algebra EvaluatedKetMode begin
        @basis number(n ∈ ℕ₀) begin end
    end
    q = EvaluatedKetMode(:evaluated_q)
    r = EvaluatedKetMode(:evaluated_r)
    @variables g h n
    q0, q1, q2 = q.number(0), q.number(1), q.number(2)
    r0, r1 = r.number(0), r.number(1)
    a, b, excluded = q0 * r1, q1 * r0, q2 * r1
    states = (q.number, r.number)
    labels = [(1, 0), (0, 1), (0, 0)]
    ψ = g * a + im * (g + 1//2)^2 * b + h * excluded

    value, evaluate = to_numeric(ψ, Dict(), Dict(g => 1f0); states, labels,
                                 storage=:sparse, return_evaluator=true)
    @test value isa SparseArrays.SparseVector
    @test value == ComplexF32[2.25im, 1, 0]
    @test evaluate() == value
    for T in (Float32, Float64, BigFloat)
        point = Dict(g => T(2))
        result = evaluate(Dict(:g => T(2)))
        @test eltype(result) === Complex{T}
        @test isequal(result, to_numeric(ψ, Dict(), point; states, labels, storage=:sparse))
    end
    @test_throws ArgumentError to_numeric(q.number(n), Dict(), Dict(n => 0);
                                         states=q.number, labels=0:1, return_evaluator=true)

    calls = Ref(0)
    function generator(i)
        calls[] += 1
        return i == 0 ? [1.0, 0.0] : i == 1 ? [0.0, 1.0] : [0.0, 0.0]
    end
    generated, replay = to_numeric(ψ, Dict(), Dict(g => 1f0); states=generator, return_evaluator=true)
    @test generated == ComplexF64[0, 1, 2.25im, 0]
    before = calls[]
    @test replay(Dict(g => 2f0)) == ComplexF64[0, 2, 6.25im, 0]
    @test calls[] == before
    @test replay() == generated

    # Missing bindings with zero coefficient can become active at a later point.
    fixed, update = to_numeric(a + g*b, Dict(q0 => [1, 0], r1 => [0, 1]), Dict(g => 0);
                               return_evaluator=true)
    @test fixed == [0, 1, 0, 0]
    @test_throws ArgumentError update(Dict(g => 2))

    local_data = [3.0, 0.0]
    base = Dict(q2 => local_data)
    cartesian = (0:1, 0:1)
    initial, projected = to_numeric(a + g * excluded, base, Dict(g => 0f0);
                                    states, labels=cartesian, scalar=2, return_evaluator=true)
    @test initial == [0, 2, 0, 0]
    fill!(local_data, 0)
    @test projected(Dict(g => 1f0)) == [0, 8, 0, 0]

    direct, rerun = to_numeric(a + g * excluded, Dict(excluded => [0, 0, 3]), Dict(g => 1);
                               states, labels, return_evaluator=true)
    @test direct == [0, 1, 3]
    @test rerun(Dict(g => 2)) == [0, 1, 6]

    extension = Base.get_extension(SymbolicQuantumTheory, :SymbolicQuantumTheoryQuantumToolboxExt)
    if extension !== nothing
        qt = extension.QT
        native = Dict(a => kron(qt.basis(2, 0), qt.basis(2, 1)), b => kron(qt.basis(2, 1), qt.basis(2, 0)))
        value, update = to_numeric(a + g*b, native, Dict(g => 2); return_evaluator=true)
        @test qt.isket(value)
        @test value.data == [0, 1, 2, 0]
        @test update(Dict(g => 3)).data == [0, 1, 3, 0]
    end
end
