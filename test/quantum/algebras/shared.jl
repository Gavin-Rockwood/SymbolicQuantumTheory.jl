include(joinpath(source_root, "quantum", "algebras", "algebras.jl"))

const CountedExpr = QExpr{CountedFormalism}
const counted_compilations = Ref(0)

function compile_quantum_algebra(::Type{CountedFormalism}, space, rules)
    counted_compilations[] += 1
    entries = get(rules, :reductions, get(rules, :products, ()))
    return (; rules, prepared=Dict(entries))
end

function compile_quantum_algebra(::Type{BareFormalism}, space, rules)
    return (; rules, prepared=nothing)
end

simplify(expr::CountedExpr, algebra::QAlgebra{CountedFormalism}) =
    get(getfield(algebra, :_prepared), expr, expr)

function counted_model(space, factory, captures)
    x, y = CountedExpr((:x, space)), CountedExpr((:y, space))
    rules = (; reductions=(x * x => captures.gain * y, y * y => x))
    return QAlgebra{CountedFormalism}(space; rules, members=(; generators=(; x, y)), factory)
end

function quantum_algebra_macro(::Type{CountedFormalism}, ::Module, name::Symbol, space, body)
    section = only(algebra_macro_entries!(Any[], body))
    Meta.isexpr(section, :macrocall, 3) && first(section.args) === Symbol("@generators") ||
        throw(ArgumentError("expected @generators"))
    model = GlobalRef(@__MODULE__, :counted_model)
    factory = GlobalRef(@__MODULE__, :QuantumDeclarationFactory)
    gain = last(section.args)
    return :($(esc(name)) = let captured = (; gain=$(esc(gain)))
        $model($(esc(space)), $factory($model, captured), captured)
    end)
end

@testset "Shared algebra declarations without canonical mechanics" begin
    @test !isdefined(@__MODULE__, :CanonicalQuantumMechanics)
    X = Space(:counted)
    gain = 2
    before = counted_compilations[]
    @algebra Model{CountedFormalism} X begin
        @generators gain
    end
    gain = 5
    @test Model isa QAlgebra{CountedFormalism}
    summary = repr(Model)
    @test occursin("QAlgebra", summary) && occursin("reductions", summary)
    @test !occursin('\n', summary)
    @test Model.space === X
    @test keys(Model.generators) == (:x, :y)
    @test Model.generators.x == Model.x
    @test Model.x.algebra === Model.y.algebra === Model
    @test (Model.x * Model.x).algebra === Model
    @test commutator(Model.x, Model.y) == Model.x * Model.y - Model.y * Model.x
    @test commutator(Model.x, Model.y).algebra === Model
    @test anticommutator(Model.x, Model.y) == Model.x * Model.y + Model.y * Model.x
    @test anticommutator(Model.x, Model.y).algebra === Model
    @test Model.reductions == (Model.x * Model.x => 2 * Model.y, Model.y * Model.y => Model.x)
    @test simplify(Model.x * Model.x, Model) == 2 * Model.y
    @test simplify(Model.y * Model.y, Model) == Model.x
    @test counted_compilations[] == before + 1
    @test !(:_prepared in propertynames(Model))

    left, right = Model(:left), Model(:right; gain=3)
    @test left.x.algebra === left
    @test right.x.algebra === right
    @test left.x != right.x
    @test !(@isdefined x)
    @test !(@isdefined y)
    @test right.reductions[1] == (right.x * right.x => 3 * right.y)
    child = right(:child)
    @test child.reductions[1] == (child.x * child.x => 3 * child.y)
    @test_throws ArgumentError Model(:unknown; unknown=3)

    repeated = Model(:left)
    @test isequal(left, repeated)
    @test hash(left) == hash(repeated)
    @test left != right
    @test QAlgebra{CountedFormalism}() != QAlgebra{BareFormalism}()
    @test_throws ArgumentError QAlgebra{CountedFormalism}(X;
        members=(; generators=(; mixed=QExpr{BareFormalism}(:mixed))))
    @test_throws ArgumentError QAlgebra{CountedFormalism}(X;
        rules=(; reductions=(CountedExpr(:x) => QExpr{BareFormalism}(:mixed),)))
end

@testset "Rule-only algebra inference without canonical mechanics" begin
    a, b = CountedExpr(:a), CountedExpr(:b)
    @algebra Inferred begin
        @products a * a => b
    end
    @test Inferred isa QAlgebra{CountedFormalism}
    @test Inferred.products == (a * a => b,)
    b = CountedExpr(:reassigned)
    @test Inferred().products == (a * a => CountedExpr(:b),)
    @test Inferred(; b).products == (a * a => b,)
    @test_throws ArgumentError Inferred(; b=QExpr{BareFormalism}(:b))
    @test_throws ArgumentError Inferred(; a=QExpr{BareFormalism}(:a), b=QExpr{BareFormalism}(:b))
end
