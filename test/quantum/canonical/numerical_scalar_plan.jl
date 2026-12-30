using Test, SymbolicQuantumTheory
using Symbolics: @variables
@testset "Shared numerical scalar expressions" begin
    sqt = SymbolicQuantumTheory
    @variables x y unused
    shared = sin(x + y)
    builder = sqt.NumericalScalarBuilder((x, y, unused))
    first = sqt.lower_numerical_scalar!(builder, shared)
    next = sqt.lower_numerical_scalar!(builder, shared^2 + im*shared)
    @test sqt.lower_numerical_scalar!(builder, shared) == first
    plan = sqt.NumericalScalarPlan(builder)
    @test count(node -> node.operation === sin, plan.instructions) == 1
    for F in (Float32, Float64, BigFloat)
        a, b = F(1) / F(4), F(1) / F(3)
        values = sqt.evaluate_numerical_scalars(plan, (a, b, missing), F)
        weight = sin(a + b)
        @test values[first] === weight || values[first] == weight
        @test values[next] isa Complex{F}
        @test values[next] ≈ weight^2 + im*weight
        @test sqt.evaluate_numerical_scalars(plan, (a, b, missing), F; slots=(first,))[first] == weight
    end
    @test_throws ArgumentError sqt.evaluate_numerical_scalars(plan, (missing, 1, missing))
    @test_throws ArgumentError sqt.lower_numerical_scalar!(sqt.NumericalScalarBuilder((x,)), y)
    @test_throws ArgumentError sqt.lower_numerical_scalar!(builder, log(x))
    exact = sqt.NumericalScalarBuilder((x, y))
    slot = sqt.lower_numerical_scalar!(exact, (x + y)^2)
    varied = sqt.lower_numerical_scalar!(exact, x^y)
    base = sqt.lower_numerical_scalar!(exact, x)
    plan = sqt.NumericalScalarPlan(exact)
    @test sqt.evaluate_numerical_scalars(plan, (1//3, 1//6); slots=(slot,))[slot] === 1//4
    @test sqt.evaluate_numerical_scalars(plan, (4, 0.5f0), Float32)[varied] === 2f0
    @test plan.instructions[slot].literal isa Integer
    @test plan.instructions[varied].literal === nothing
    @test sqt.evaluate_numerical_scalars(plan, (4, missing); slots=(base,))[base] === 4
end

@testset "Evaluator selector identities" begin
    @algebra ReplayNameFixture HilbertSpace(:replay_name_fixture; dimension=2) begin
        @operator A
    end
    x = only(@variables same_name::Real)
    y = only(@variables same_name::Int)
    @test !isequal(x, y)
    a = ReplayNameFixture.A
    matrix = [0 1; 1 0]
    result, evaluate = to_numeric((x + 2y)*a, Dict(a => matrix), Dict(x => 3, y => 2);
                                  return_evaluator=true)
    @test result == 7matrix
    @test evaluate(Dict(y => 1)) == 5matrix
    @test_throws ArgumentError evaluate(Dict(:same_name => 1))
    @variables unrelated
    @test evaluate(Dict(unrelated => 1, :another_name => 2)) == result
    @test_throws ArgumentError evaluate(Dict(x + y => 1))
end
