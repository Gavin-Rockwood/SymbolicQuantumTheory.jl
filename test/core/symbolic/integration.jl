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
