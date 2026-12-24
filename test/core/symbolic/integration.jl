import Symbolics
import SymbolicUtils
import TermInterface

@testset "Guarded Symbolics division" begin
    Symbolics.@variables a b
    require_a = Assumption(a, Nonzero())
    known_a = Relations(; assumptions=(require_a,))
    unknown = guarded_divide(a, a)

    @test unknown isa ScalarQuotient
    @test unknown.method === guarded_divide
    @test unknown.arguments === (a, a)
    @test_throws MethodError ScalarQuotient([], a)
    @test domain_requirements(unknown) == (require_a,)
    @test domain_conditions(unknown) == (require_a,)
    @test isempty(domain_conditions(unknown, known_a))
    @test guarded_divide(unknown) == unknown
    @test isequal(guarded_divide(unknown, known_a), a / a)
    @test isone(guarded_divide(a, a, known_a))
    @test isequal(guarded_divide(a, 2), a / 2)
    @test isequal(guarded_divide(a + b, a, known_a), (a + b) / a)
    @test isequal(guarded_divide(1, complex(a, 1)), 1 / complex(a, 1))
    @test guarded_divide(1, complex(a, b)) isa ScalarQuotient

    @test_throws DomainError guarded_divide(a, 0)
    @test_throws DomainError guarded_divide(a, Symbolics.Num(0))
    @test_throws DomainError guarded_divide(a, a - a)
    @test_throws DomainError guarded_divide(a, 0, Relations(; assumptions=(Assumption(0, Nonzero()),)))
    zero_a = Relations(; assumptions=(Assumption(a, Not(Nonzero())),))
    @test_throws DomainError guarded_divide(unknown, zero_a)

    nested = guarded_divide(unknown, 2)
    @test nested.arguments === (unknown, 2)
    @test domain_conditions(nested) == (require_a,)
    @test guarded_divide(nested, known_a) == 0.5
    @test_throws DomainError guarded_divide(nested, zero_a)
end

@testset "Typed TermInterface traversal" begin
    X, Y, Z = Space.((:X, :Y, :Z))
    f = Map(:f, X, Y; properties=(Injective(),))
    g = Map(:g, Y, Z; properties=(Injective(),))
    h = Map(:h, Y, Z; properties=(Injective(),))
    composite = g ∘ f
    x = Point(X, :x)
    evaluated = f(x)

    @test !TermInterface.iscall(f)
    @test !TermInterface.isexpr(f)
    @test !TermInterface.iscall(x)
    @test TermInterface.isexpr(composite)
    @test TermInterface.iscall(composite)
    @test TermInterface.head(composite) === TermInterface.operation(composite) === (∘)
    @test TermInterface.sorted_children(composite) === TermInterface.arguments(composite) === (g, f)
    @test TermInterface.arguments(evaluated) === (f, x)
    @test TermInterface.operation(evaluated) === evaluate

    for term in (f, x, composite, evaluated, identitymap(X))
        rebuilt = TermInterface.maketerm(typeof(term), term.method, collect(term.arguments),
                                        TermInterface.metadata(term))
        @test rebuilt === term
    end
    @test TermInterface.maketerm(Map, (∘), [h, f], nothing) == h ∘ f
    changed = TermInterface.maketerm(Map, (∘), [h, f], TermInterface.metadata(composite))
    @test changed.arguments === (h, f)
    @test hasprop(changed, Injective())
    @test_throws DimensionMismatch TermInterface.maketerm(Map, (∘), [f, g], nothing)
    @test_throws ArgumentError TermInterface.maketerm(
        Map, (∘), [Map(:plain, Y, Z), f], TermInterface.metadata(composite))
    @test_throws ArgumentError TermInterface.maketerm(
        Point, evaluate, (f, Point(Y, :y)), TermInterface.metadata(evaluated))
end

@testset "Directed structural symbolic rules" begin
    X, Y = Space.((:X, :Y))
    f = Map(:f, X, X)
    second_f = Map(:f, Space(:X), Space(:X))
    injective_f = Map(:f, X, X; properties=(Injective(),))
    g = Map(:g, X, X)
    other_endpoints = Map(:g, Y, Y)
    repeated = SymbolicUtils.@rule ((~a) ∘ (~a)) => ~a
    @test repeated(f ∘ second_f) == f
    @test repeated(f ∘ injective_f) === nothing
    @test symbolic_rewrite_once(f ∘ injective_f, repeated) == f ∘ injective_f

    composite = g ∘ f
    flip = SymbolicUtils.@rule ((~a) ∘ (~b)) => (~b) ∘ (~a)
    @test symbolic_rewrite_once(composite, flip).arguments === (f, g)
    @test symbolic_rewrite_once(composite, flip; premise=(term, relations) -> false) === composite
    @test symbolic_rewrite_once(g ∘ (f ∘ second_f), repeated).arguments === (g, second_f)
    Z = Space(:Z)
    unflippable = Map(:to_z, Y, Z) ∘ Map(:to_y, X, Y)
    @test symbolic_rewrite_once(unflippable, flip) === unflippable
    evaluated = unflippable(Point(X, :x))
    @test symbolic_rewrite_once(evaluated, flip) === evaluated
    broken = SymbolicUtils.@rule ((~a) ∘ (~b)) => error("unexpected rule failure")
    @test_throws SymbolicUtils.RuleRewriteError symbolic_rewrite_once(composite, broken)

    injective_pair = injective_f ∘ injective_f
    erase_guarantee = SymbolicUtils.@rule ((~a) ∘ (~a)) => f
    @test symbolic_rewrite_once(injective_pair, erase_guarantee) === injective_pair
    replace_map = SymbolicUtils.@rule ((~a) ∘ (~b)) => other_endpoints
    @test symbolic_rewrite_once(composite, replace_map) === composite

    Symbolics.@variables a b
    known_a = Relations(; assumptions=(Assumption(a, Nonzero()),))
    zero_a = Relations(; assumptions=(Assumption(a, Not(Nonzero())),))
    quotient = guarded_divide(a, a)
    nested = guarded_divide(quotient, 2)
    cancel = SymbolicUtils.@rule guarded_divide(~den, ~den) => 1
    @test symbolic_rewrite_once(quotient, cancel) === quotient
    @test symbolic_rewrite_once(quotient, cancel, zero_a) === quotient
    @test symbolic_rewrite_once(quotient, cancel, known_a) == 1
    @test symbolic_rewrite_once(nested, cancel) === nested
    @test symbolic_rewrite_once(nested, cancel, known_a) == 0.5

    pending_b = guarded_divide(b, b)
    introduce_condition = SymbolicUtils.@rule guarded_divide(~den, ~den) => pending_b
    @test symbolic_rewrite_once(quotient, introduce_condition, known_a) === quotient
end

module SymbolicsThenSQT
using Symbolics
using SymbolicQuantumTheory

shared_simplify() = simplify
shared_expand() = expand
shared_factors() = factors

function simplify_scalar_and_operator()
    @variables x
    @algebra SimplifyQubit begin
        @unitary @hermitian X
    end
    scalar = simplify((x + 1)^2 - x^2 - 1; expand=true)
    composed = simplify(SimplifyQubit.X * SimplifyQubit.X)
    expected = SymbolicQuantumTheory.operator(identitymap(SimplifyQubit.space))
    return isequal(scalar, 2x), composed == expected
end
end

module SQTThenSymbolics
using SymbolicQuantumTheory
using Symbolics

shared_simplify() = simplify
shared_expand() = expand
shared_factors() = factors
end

@testset "Symbolics and SQT share the simplify binding" begin
    @test SymbolicsThenSQT.shared_simplify() === Symbolics.simplify === SymbolicUtils.simplify
    @test SQTThenSymbolics.shared_simplify() === Symbolics.simplify
    scalar, operator = SymbolicsThenSQT.simplify_scalar_and_operator()
    @test scalar
    @test operator
end

@testset "Symbolics and SQT share expand and factors" begin
    Symbolics.@variables x y
    H = HilbertSpace(:H)
    A = SymbolicQuantumTheory.operator(:A, H)
    B = SymbolicQuantumTheory.operator(:B, H)
    X, Y = Space.((:X, :Y))
    f, g = Map(:f, X, X), Map(:g, X, X)

    for import_order in (SymbolicsThenSQT, SQTThenSymbolics)
        expand = import_order.shared_expand()
        factors = import_order.shared_factors()
        @test expand === Symbolics.expand
        @test factors === Symbolics.factors
        @test isequal(expand((x + 1)^2), x^2 + 2x + 1)
        @test expand(A * (A + B)) == A * A + A * B
        @test expand(2 * A + 2 * B; group_coefficients=true) == 2 * (A + B)
        @test isequal(prod(factors(2x * y)), 2x * y)
        @test isequal(only(factors(x + y)), x + y)
        @test factors(X × Y) == (X, Y)
        @test_throws ArgumentError factors(X)
        @test factors(f) == (f,)
        @test factors(g ∘ f) == (g, f)
        @test isempty(factors(identitymap(X)))
    end
end

@testset "Public Symbolics bindings" begin
    for name in intersect(names(Symbolics), names(SymbolicQuantumTheory))
        name === :Equation && continue
        @test getproperty(Symbolics, name) === getproperty(SymbolicQuantumTheory, name)
    end
    @test Symbolics.Equation !== SymbolicQuantumTheory.Equation
end
