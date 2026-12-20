module QuantumNamespaceFixture
using SymbolicQuantumTheory

function caller_bindings()
    return Set(name for name in names(@__MODULE__; all=true, imported=false)
               if Base.isidentifier(String(name)) && isdefined(@__MODULE__, name))
end

const before_charge = caller_bindings()
@algebra Charge begin
    @operator N
    @unitary S
    @derived jump = (S + S') / 2
    @basis charge(n ∈ ℤ) begin
        @eigen N => n
        @action S => charge(n + 1)
    end
end
const new_charge_bindings = setdiff(caller_bindings(), before_charge, Set((:before_charge,)))

const N = :caller_N
const S = :caller_S
const jump = :caller_jump
const charge = :caller_charge
const before_reverse = caller_bindings()
@algebra ReverseCharge begin
    @operator N
    @unitary S
    @derived jump = (S + S') / 2
    @basis charge(n ∈ ℤ) begin
        @eigen N => -n
        @action S => charge(n - 1)
    end
end
const new_reverse_bindings = setdiff(caller_bindings(), before_reverse, Set((:before_reverse,)))
end

@testset "Declarative algebra binds only its namespace at top level" begin
    @test QuantumNamespaceFixture.new_charge_bindings == Set((:Charge,))
    @test QuantumNamespaceFixture.new_reverse_bindings == Set((:ReverseCharge,))
    charge_model = QuantumNamespaceFixture.Charge
    @test charge_model isa QAlgebra{CanonicalQuantumMechanics}
    @test simplify(charge_model.S * charge_model.charge(2)) == charge_model.charge(3)
    @test isequal(simplify(charge_model.charge(3)' * charge_model.jump * charge_model.charge(2)),
                  1 // 2)
    @test QuantumNamespaceFixture.N === :caller_N
    @test QuantumNamespaceFixture.S === :caller_S
    @test QuantumNamespaceFixture.jump === :caller_jump
    @test QuantumNamespaceFixture.charge === :caller_charge
    reverse_model = QuantumNamespaceFixture.ReverseCharge
    @test simplify(reverse_model.S * reverse_model.charge(2)) == reverse_model.charge(1)
    @test simplify(reverse_model.N * reverse_model.charge(2)) == -2 * reverse_model.charge(2)
    @test simplify(charge_model.N * charge_model.charge(2)) == 2 * charge_model.charge(2)
    partial = charge_model.S * reverse_model.charge(0)
    @test domain(partial) == Set((charge_model.space,))
    @test codomain(partial) == Set((charge_model.space, reverse_model.space))
    @test simplify(partial * charge_model.charge(0)) ==
          charge_model.charge(1) * reverse_model.charge(0)
    conflicting = reverse_model(charge_model.space)
    @test_throws ArgumentError charge_model.S * conflicting.charge(0)

    (; N, S, jump, charge) = charge_model
    @test N == charge_model.N
    @test S == charge_model.S
    @test jump == charge_model.jump
    @test charge(2) == charge_model.charge(2)

    @test charge_model.operators isa NamedTuple
    @test charge_model.families isa NamedTuple
    @test charge_model.derived isa NamedTuple
    @test keys(charge_model.operators) == (:N, :S)
    @test keys(charge_model.families) == (:charge,)
    @test keys(charge_model.derived) == (:jump,)
    @test simplify(charge_model.operators.S * charge_model.families.charge(2)) == charge(3)
    @test isequal(simplify(charge(3)' * charge_model.derived.jump * charge(2)), 1 // 2)
    @test all(name -> hasproperty(charge_model, name),
              (:N, :S, :charge, :jump, :operators, :families, :derived, :space, :core))
    @test Set(propertynames(charge_model)) ==
          Set((:space, :products, :actions, :commutators, :adjoints, :traces, :core,
               :operators, :families, :derived, :N, :S, :charge, :jump))
    @test !hasproperty(charge_model, :missing_member)
end

function quantum_namespace_in_function()
    N, S, jump = :N, :S, :jump
    @algebra Scoped begin
        @operator N Extra
        @unitary S
        @derived jump = (S + S') / 2
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @eigen Extra => n
            @action S => charge(n + 1)
        end
    end
    return Scoped, (N, S, jump), (@isdefined(Extra), @isdefined(charge))
end

@testset "Function scope, reserved names and empty groups" begin
    scoped, originals, extra_bindings = quantum_namespace_in_function()
    @test originals == (:N, :S, :jump)
    @test extra_bindings == (false, false)
    @test simplify(scoped.S * scoped.charge(0)) == scoped.charge(1)
    @test simplify(scoped.Extra * scoped.charge(1)) == scoped.charge(1)

    @algebra OperatorsOnly begin
        @operator Standalone
    end
    empty = NamedTuple()
    @test keys(OperatorsOnly.operators) == (:Standalone,)
    @test OperatorsOnly.families === empty
    @test OperatorsOnly.derived === empty
    @test !(@isdefined Standalone)
    @test QAlgebra().operators === empty
    @test QAlgebra().families === empty
    @test QAlgebra().derived === empty
    @test isempty(QAlgebra().traces)

    for reserved in (:space, :products, :actions, :commutators, :adjoints, :traces, :core,
                     :operators, :families, :derived, :_members, :_factory)
        declaration = :(@algebra Reserved begin
            @operator $reserved
        end)
        @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
    end
end
