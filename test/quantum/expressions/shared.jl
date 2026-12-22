module SharedQuantumExpressionsTest

using Test

const source_root = joinpath(@__DIR__, "..", "..", "..", "src")
include(joinpath(source_root, "core", "core.jl"))

@testset "Core algebra without quantum" begin
    @test !isdefined(@__MODULE__, :QuantumFormalism)
    X = Space(:core_algebra)
    f = Map(:f, X, X)
    @algebra core_rules begin
        @products f ∘ f => identitymap(X)
    end
    @test core_rules isa Algebra
    @test simplify(f ∘ f, core_rules) == identitymap(X)

    F = ComplexField()
    V, W = VectorSpace(:core_trace_left, F), VectorSpace(:core_trace_right, F)
    product = indexed_tensor(:left => V, :right => W)
    trace_map = identitymap(product)
    value = tr(trace_map)
    @test value isa Point && belongs(value, F)
    @test domain(ptrace(trace_map, :right)) == indexed_tensor(:left => V)
end

include(joinpath(source_root, "quantum", "interface.jl"))
include(joinpath(source_root, "quantum", "expressions", "qexpr.jl"))

struct BareFormalism <: QuantumFormalism end
struct CountedFormalism <: QuantumFormalism end

expression_metadata(::Type{CountedFormalism}, method, arguments) =
    (operation=method, arity=length(arguments))

quantum_argument_identity(expr::QExpr{CountedFormalism}) =
    expr.method === (+) ? Tuple(sort(collect(expr.arguments); by=repr)) : expr.arguments

tr(expr::QExpr{CountedFormalism}; kwargs...) = length(expr.arguments)
ptrace(::QExpr{CountedFormalism}, systems::Tuple; kwargs...) = QExpr{CountedFormalism}(systems)

@testset "Shared expressions without a canonical formalism" begin
    @test !isdefined(@__MODULE__, :CanonicalQuantumMechanics)
    @test !applicable(QExpr, :x)

    Bare = QExpr{BareFormalism}
    x, y = Bare(:x), Bare(:y)
    @test x._metadata === (x * y)._metadata === nothing
    @test x * y != y * x
    @test x + y != y + x
    @test_throws ArgumentError tr(x; relations=Relations())
    @test_throws ArgumentError ptrace(x, (:left,); relations=Relations())

    Counted = QExpr{CountedFormalism}
    a, b, c = Counted(:a), Counted(:b), Counted(:c)
    @test a.method === identity
    @test a.arguments == (:a,)
    @test a._metadata === (operation=identity, arity=1)
    @test a != Bare(:a)
    @test tr(a * b) == 2
    @test ptrace(a * b, (:left,)) == Counted((:left,))
    @test_throws ArgumentError ptrace(a * b, :left)

    for operation in (+, *)
        left = operation(operation(a, b), c)
        right = operation(a, operation(b, c))
        @test typeof(left) === Counted
        @test left.arguments == right.arguments == (a, b, c)
        @test left._metadata === right._metadata === (operation=operation, arity=3)
        @test isequal(left, right)
        @test hash(left) == hash(right)
    end

    product = a * b
    rebuilt = Counted(product.method, (product.arguments..., c), product.algebra)
    @test product._metadata === (operation=(*), arity=2)
    @test rebuilt._metadata === (operation=(*), arity=3)
    @test rebuilt == product * c
    @test (a * (b + c)).arguments == (a, b + c)
    @test a * b != b * a
    @test isequal(a + b, b + a)
    @test hash(a + b) == hash(b + a)

    @test (a / 2).arguments == (Counted(1 // 2), a)
    @test (a - 2).arguments == (a, -Counted(2))
    @test (a')._metadata === (operation=adjoint, arity=1)
    @test sprint(show, 2 * a + b') == "((2 * :a) + :b†)"
    @test_throws ArgumentError Counted([:a])
end

include(joinpath(@__DIR__, "..", "algebras", "shared.jl"))
include(joinpath(@__DIR__, "..", "algebras", "closure_shared.jl"))

struct LocalObservableFormalism <: QuantumFormalism end
const LocalObservable = QExpr{LocalObservableFormalism}

function expression_metadata(::Type{LocalObservableFormalism}, method, arguments)
    method === identity && return (only(arguments).site,)
    return Tuple(unique(site for factor in arguments for site in factor._metadata))
end

compile_quantum_algebra(::Type{LocalObservableFormalism}, space, rules) =
    (; rules, prepared=(; background=:finite_lattice))

@testset "Ordered local observables without canonical mechanics" begin
    @test !isdefined(@__MODULE__, :CanonicalQuantumMechanics)
    theory = QAlgebra{LocalObservableFormalism}()
    @test theory.space === nothing
    x = LocalObservable(identity, ((label=:x, site=:left),), theory)
    y = LocalObservable(identity, ((label=:y, site=:right),), theory)
    z = LocalObservable(identity, ((label=:z, site=:left),), theory)
    xy = x * y
    @test xy * z == x * (y * z)
    @test (xy * z).arguments == (x, y, z)
    @test (xy * z)._metadata == (:left, :right)
    @test xy != y * x
    @test isequal(x, LocalObservable(identity, ((label=:x, site=:left),), theory))
    @test hash(xy * z) == hash(x * (y * z))
end

end
