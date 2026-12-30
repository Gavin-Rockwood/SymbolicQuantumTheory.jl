using Test
using LinearAlgebra: Diagonal, I, kron
using SparseArrays: issparse, sparse
using Symbolics: @variables
using SymbolicQuantumTheory

@testset "Numerical operator conversion with a shared binding dictionary" begin
    left = HilbertSpace(:numeric_left; dimension=2)
    right = HilbertSpace(:numeric_right; dimension=3)
    X = operator(:X, left)
    Y = operator(:Y, right)
    ψ, ϕ, χ = ket(:ψ, left), ket(:ϕ, right), ket(:χ, left)
    x = [0 1; 1 0]
    y = Diagonal([1, 2, 4])
    i2, i3 = Matrix{Int}(I, 2, 2), Matrix{Int}(I, 3, 3)
    @variables g spectator t
    H = X + g * Y + 2
    bindings = Dict(X => x, Y => y, ϕ * ψ => [1, 0, 0, 0, 0, 0])
    values = Dict(:g => 3, spectator => 7)
    @test :to_numeric in names(SymbolicQuantumTheory)
    @test :compile ∉ names(SymbolicQuantumTheory)
    @test to_numeric(H, bindings, values; time=t) == kron(i3, x) + 3kron(y, i2) + 2kron(i3, i2)
    @test to_numeric(H, bindings, values; spaces=(left, right), scalar=-1) ==
          -(kron(x, i3) + 3kron(i2, y) + 2kron(i2, i3))
    @test to_numeric(X, bindings, values) == x
    @test to_numeric(X, bindings; spaces=(right, left)) == kron(i3, x)
    @test_throws ArgumentError to_numeric(H, merge(bindings, Dict(χ * ϕ => ones(6))), values)
    @test_throws ArgumentError to_numeric(H, merge(bindings, Dict(ψ => x)), values)
    @test_throws ArgumentError to_numeric(X, Dict(X => [1, 0]))
    @test_throws ArgumentError to_numeric(X, bindings; states=n -> [1, 0])
    @test_throws ArgumentError to_numeric(X, Dict(X => x); time=0.25)
    @test_throws ArgumentError to_numeric(t * X, Dict(X => x), Dict(t => 1); time=t)
    @test_throws ArgumentError to_numeric(ψ', Dict(ψ => [1, 0]))
end

@testset "Basis callbacks work with no positional assignments" begin
    @algebra NumericGeneratedBasis HilbertSpace(:generated_basis; dimension=2) begin
        @basis z(n ∈ 0:1) begin
        end
    end
    q = NumericGeneratedBasis
    vector(n) = n == 0 ? [1, 0] : [0, 1]
    ψ = q.z(0) + 2 * q.z(1)
    @test to_numeric(ψ; states=Dict(q.z => vector)) == [1, 2]
    @test to_numeric(ψ; states=vector, scalar=2) == [2, 4]
end

@testset "Symbolic coefficients follow supplied floating precision" begin
    @variables g unused
    q = HilbertSpace(:numeric_precision; dimension=2)
    X, ψ = operator(:X, q), ket(:ψ, q)
    rational = big(1)//big(7)
    radical = SymbolicQuantumTheory.held_rational_power(2, 1//2)
    weight = sqrt(g) + rational
    for T in (Float32, Float64, BigFloat)
        matrix = T[0 1; 1 0]
        vector = T[1, 0]
        fixed = Dict{Any,Any}(g => T(2), unused => BigFloat(123))
        reference = sqrt(T(2)) + T(rational)
        result = to_numeric(weight * X, Dict(X => matrix), fixed)
        @test eltype(result) === T
        @test result ≈ reference * matrix
        sparse_result = to_numeric(im * weight * X, Dict(X => sparse(matrix)), fixed)
        @test issparse(sparse_result)
        @test eltype(sparse_result) === Complex{T}
        @test sparse_result ≈ im * reference * matrix
        state = to_numeric(weight * ψ, Dict(ψ => vector), fixed)
        @test eltype(state) === T
        @test state ≈ reference * vector
        @test to_numeric(ψ, Dict(ψ => vector); scalar=rational) == T(rational) * vector
        @test to_numeric(radical * X, Dict(X => matrix)) ≈ sqrt(T(2)) * matrix
        @test eltype(to_numeric(radical * X, Dict(X => matrix))) === T
        zero_result = to_numeric(X, Dict(X => matrix); scalar=0)
        @test eltype(zero_result) === T
        @test iszero(zero_result)
        @test eltype(to_numeric(g * ψ, Dict(ψ => vector), Dict(g => zero(T)))) === T
        @test eltype(to_numeric(g * ψ, Dict(ψ => complex.(vector)), Dict(g => zero(T)))) === Complex{T}
    end
    matrix = Float32[0 1; 1 0]
    vector = Float32[1, 0]
    @test eltype(to_numeric((0.5 + g) * X, Dict(X => matrix), Dict(g => 2f0))) === Float32
    @test eltype(to_numeric((0.5 + g) * ψ, Dict(ψ => vector), Dict(g => 2f0))) === Float32
    @test eltype(to_numeric(weight * X, Dict(X => matrix), Dict(g => 2.0))) === Float64
    @test eltype(to_numeric(weight * X, Dict(X => matrix), Dict(g => BigFloat(2)))) === BigFloat
    @test eltype(to_numeric(X, Dict(X => matrix); scalar=2.0)) === Float64
    @test eltype(to_numeric(ψ, Dict(ψ => vector); scalar=2.0)) === Float64
end

@testset "Prepared operator compilation refreshes scalar bindings" begin
    @variables g h
    q = HilbertSpace(:prepared_numeric_operator; dimension=2)
    X = operator(:X, q)
    matrix = Float32[0 1; 1 0]
    H = (sqrt(g) + big(1)//big(7)) * X + h
    for binding in (matrix, sparse(matrix))
        bindings = Dict(X => binding)
        plan = SymbolicQuantumTheory.prepare_numeric_operator(H, (q,), bindings;
            parameters=(h, g), scalar=2, energy_shift=1)
        @test isequal(plan.parameters, (h, g))
        for T in (Float32, Float64, BigFloat)
            h_value, g_value = T(2), T(3)
            result = plan((h_value, g_value))
            expected = to_numeric(H, bindings, Dict(h => h_value, g => g_value);
                                  scalar=2, energy_shift=1)
            @test eltype(result) === T
            @test issparse(result) == issparse(binding)
            @test result ≈ expected
        end
        @test_throws ArgumentError plan((2,))
        @test_throws ArgumentError plan((Inf, 3))
    end
    plan = SymbolicQuantumTheory.prepare_numeric_operator(exp(im * g * X), (q,), Dict(X => matrix))
    @test plan((0.4,)) ≈ exp(0.4im * matrix)

    initial, evaluate = to_numeric(H, Dict(X => matrix), Dict(h => 2f0, g => 3f0);
                                   scalar=2, energy_shift=1, return_evaluator=true)
    @test initial isa Matrix{Float32}
    @test initial ≈ 2f0 * ((sqrt(3f0) + 1f0/7f0) * matrix + I)
    updated = evaluate(Dict(:g => BigFloat(4)))
    @test updated isa Matrix{BigFloat}
    @test updated ≈ to_numeric(H, Dict(X => matrix), Dict(h => 2f0, g => BigFloat(4));
                               scalar=2, energy_shift=1)
    matrix[1, 2] = 12
    @test evaluate() == initial
end
