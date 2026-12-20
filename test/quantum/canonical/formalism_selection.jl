module AlgebraFormalismSelectionTests

using Test
using SymbolicQuantumTheory

const Canonical = CanonicalQuantumMechanics

@testset "Explicit and inferred canonical algebras" begin
    H = HilbertSpace(:selected_charge)
    step = 2

    @algebra TypedCharge{Canonical} H begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + step)
        end
    end

    @algebra MarkedCharge H begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + step)
        end
        @formalism SymbolicQuantumTheory.CanonicalQuantumMechanics
    end

    @algebra InferredCharge H begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + step)
        end
    end

    step = 7
    for model in (TypedCharge, MarkedCharge, InferredCharge)
        @test model isa QAlgebra{CanonicalQuantumMechanics}
        @test model.space === H
        @test simplify(model.N * model.charge(2)) == 2 * model.charge(2)
        @test simplify(model.S * model.charge(2)) == model.charge(4)
        @test simplify(model.S' * model.S) == operator(identitymap(H))
        copy = model(:copied_charge; step=3)
        @test copy isa QAlgebra{CanonicalQuantumMechanics}
        @test copy.space != H
        @test simplify(copy.S * copy.charge(2)) == copy.charge(5)
    end
    @test !(@isdefined N)
    @test !(@isdefined S)
    @test !(@isdefined charge)
end

@testset "Explicit canonical selection applies to rule-only algebras" begin
    H = HilbertSpace(:selected_rules; dimension=2)
    A, B = operator(:A, H), operator(:B, H)
    @algebra Rules{Canonical} H begin
        @products begin
            A * A => B
        end
    end
    @algebra Empty H begin
        @formalism Canonical
    end
    @test Rules isa QAlgebra{CanonicalQuantumMechanics}
    @test Rules.space === H
    @test simplify(A * A, Rules) == B
    @test simplify(A * A, Rules(; B=A)) == A
    @test Empty isa QAlgebra{CanonicalQuantumMechanics}
    @test Empty.space === H
end

struct CustomAlgebraFormalism <: QuantumFormalism end
struct UnsupportedAlgebraFormalism <: QuantumFormalism end

function SymbolicQuantumTheory.quantum_algebra_macro(
    ::Type{CustomAlgebraFormalism}, ::Module, name::Symbol, body,
)
    section = only(SymbolicQuantumTheory.algebra_macro_entries!(Any[], body))
    Meta.isexpr(section, :macrocall, 3) && first(section.args) === Symbol("@custom_value") ||
        throw(ArgumentError("expected @custom_value"))
    return esc(Expr(:(=), name, Expr(:call, GlobalRef(Base, :identity), section.args[3])))
end

@testset "A formalism can compile its own section" begin
    local_value = 3
    @algebra Header{CustomAlgebraFormalism} begin
        @custom_value local_value
    end
    @algebra Marker begin
        @formalism CustomAlgebraFormalism
        @custom_value local_value + 1
    end
    @test Header == 3
    @test Marker == 4
end

@testset "Invalid formalism selectors" begin
    for declaration in (
        :(@algebra Invalid{Canonical, Canonical} begin end),
        :(@algebra Invalid{identity(Canonical)} begin end),
        :(@algebra Invalid{UnknownFormalism} begin end),
        :(@algebra Invalid{Int} begin end),
        :(@algebra Invalid{UnsupportedAlgebraFormalism} begin end),
        :(@algebra Invalid begin @formalism end),
        :(@algebra Invalid begin @formalism Canonical Canonical end),
        :(@algebra Invalid begin
            @formalism Canonical
            @formalism Canonical
        end),
        :(@algebra Invalid{Canonical} begin @formalism Canonical end),
        :(@algebra Invalid{Canonical} begin @formalism QuantumFormalism end),
    )
        @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
    end
end

end
