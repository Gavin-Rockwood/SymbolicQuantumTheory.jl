using Symbolics: @variables

module ProcedureScopeFixture
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Charge begin
    @operator N :hermitian
end
@algebra Boson begin
    @operator a
end
q1, q2 = Charge(:q1), Charge(:q2)
@variables n1 n2
const b1 = :caller
procedure = @procedure begin
    b1 = Boson(:b1)
    b2 = Boson(:b2)
    to_boson = Dict(q1.N => im * n1 * (b1.a' - b1.a),
                    q2.N => im * n2 * (b2.a' - b2.a))
    @step substitute to_boson
    @step expand
end
end

@testset "Procedure locals and retained algebras" begin
    fixture = ProcedureScopeFixture
    q1, q2 = fixture.q1, fixture.q2
    H = q1.N * q2.N
    output, history = fixture.procedure(H)
    @test fixture.b1 === :caller
    @test !isdefined(fixture, :b2)
    @test !isdefined(fixture, :to_boson)
    @test keys(history.algebras) == (:b1, :b2)
    @test all(value -> value isa QAlgebra, history.algebras)
    left, right = history.algebras.b1, history.algebras.b2
    @test domain(output) == codomain(output) == Set((left.space, right.space))
    x = im * fixture.n1 * (left.a' - left.a)
    y = im * fixture.n2 * (right.a' - right.a)
    @test output == expand(x * y)
    @test map(step -> step.operation, history.steps) == [substitute, expand]
    @test isempty(history)
    other, repeated = fixture.procedure(q2.N)
    @test other == expand(y)
    @test repeated.algebras === history.algebras
    @test repeated.steps !== history.steps

    @testset "Assignments evaluate once in a private scope" begin
        b1, b2, helper = :old1, :old2, :outer
        calls = Ref(0)
        capture(x) = (calls[] += 1; x)
        @procedure local_pipeline begin
            b1, b2 = capture((left, right))
            helper = q1.N => b1.a
            @step substitute helper
            helper = q2.N => b2.a
            @step substitute helper
        end
        @test calls[] == 1
        @test (b1, b2, helper) == (:old1, :old2, :outer)
        for input in (H, q1.N + q2.N)
            transformed, log = local_pipeline(input)
            @test transformed == substitute(input, Dict(q1.N => left.a, q2.N => right.a))
            @test log.algebras === (b1=left, b2=right)
        end
        @test calls[] == 1
    end

    @testset "Nested procedures merge compatible bindings" begin
        pipeline = @procedure begin
            b1 = left
            @step fixture.procedure
        end
        nested, log = pipeline(H)
        @test nested == output
        @test log.algebras === history.algebras
        conflict = @procedure begin
            b1 = right
            @step fixture.procedure
        end
        @test_throws ArgumentError conflict(H)
    end
end

@testset "Procedure algebra arguments" begin
    fixture = ProcedureScopeFixture
    left, right = fixture.Charge(:left), fixture.Charge(:right)
    q1, q2, b1 = :outer1, :outer2, :outer3
    builds = Ref(0)
    mode(label) = (builds[] += 1; fixture.Boson(label))
    n1, n2 = fixture.n1, fixture.n2
    procedure = @procedure (q1, q2) begin
        b1, b2 = mode(:first), mode(:second)
        to_boson = Dict(q1.N => n1 * b1.a, q2.N => n2 * b2.a)
        @step substitute to_boson
    end
    @test builds[] == 0
    for (first_charge, second_charge) in ((fixture.q1, fixture.q2), (left, right))
        H = first_charge.N + 2 * second_charge.N
        output, history = procedure(H, first_charge, second_charge)
        @test keys(history.algebras) == (:b1, :b2)
        a, b = history.algebras.b1, history.algebras.b2
        @test output == n1 * a.a + 2 * (n2 * b.a)
        reversed, log = procedure(H, second_charge, first_charge)
        @test reversed == n2 * log.algebras.b2.a + 2 * (n1 * log.algebras.b1.a)
        @test only(log.steps).args !== only(history.steps).args
    end
    @test builds[] == 8
    @test (q1, q2, b1) == (:outer1, :outer2, :outer3)
    @test !(@isdefined b2)

    @testset "Named and nested procedures" begin
        @variables ω
        child = @procedure (q1,) begin
            @step parameterize ω => q1.N
        end
        named = @procedure reduce_pair(q1, q2) begin
            @step child q1
            @step keep_only q1.N q2.N
        end
        @test named === reduce_pair
        H = n1 * left.N + n2 * right.N + left.N * right.N
        output, history = reduce_pair(H, right, left)
        @test output == n1 * left.N + ω * right.N
        @test isempty(history.algebras)
        @test isequal(history[ω], n2)
        @test substitute(output, history) == n1 * left.N + n2 * right.N
        @procedure alias_input(q1) begin
            source = q1
            @step child source
        end
        single, log = alias_input(n1 * left.N, left)
        @test single == ω * left.N
        @test log.algebras === (source=left,)
        @test isequal(log[ω], n1)
    end

    @testset "Invalid arguments" begin
        H = left.N * right.N
        @test_throws ArgumentError procedure(H)
        @test_throws ArgumentError procedure(H, left)
        @test_throws ArgumentError procedure(H, left, right, left)
        @test_throws ArgumentError procedure(H, left.space, right)
        @test_throws ArgumentError procedure(H, left, right.N)
        @test builds[] == 8
        for args in (:((q, q)), :(repeat_pair(q, q)), :((q.N,)), :(bad_input(q.N)))
            @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure $args begin
                @step simplify
            end))
        end
    end
end

@testset "Reusable quantum procedures" begin
    @algebra ProcedureMode begin
        @operator a
        @derived N = a' * a
    end
    b = ProcedureMode(:b)
    @variables EC EJ ω δ Ω α
    f = sqrt(8EC * EJ) - EC
    H = f * b.N

    @testset "Call semantics and argument capture" begin
        builds = Ref(0)
        function capture(value)
            builds[] += 1
            return value
        end
        scale(A, n; shift) = n * A + shift * b.N
        factors = (2,)
        procedure = @procedure begin
            @step capture(scale) capture(factors)... shift=capture(δ)
            @step expand
        end
        @test builds[] == 3
        for A in (H, b.a)
            output, history = procedure(A)
            @test output == expand(scale(A, 2; shift=δ))
            @test isempty(history)
            @test isempty(history.algebras)
            @test history.steps[1].operation === scale
            @test history.steps[1].args == (2,)
            @test isequal(history.steps[1].kwargs.shift, δ)
            @test history.steps[2].operation === expand
            @test substitute(output, history) === output
        end
        @test builds[] == 3
        @test H == f * b.N
    end

    @testset "Step order and named procedures" begin
        cosine = cos(b.a)
        facts = Relations()
        to_keep = (b.a^2, b.a^4)
        named = @procedure expand_cosine begin
            @step substitute b.N => cosine
            @step power_series at=cosine order=4
            @step simplify facts
            @step keep_only to_keep...
        end
        @test named === expand_cosine
        output, history = expand_cosine(b.N)
        expected = simplify(power_series(cosine; at=cosine, order=4), facts)
        @test output == keep_only(expected, to_keep...)
        @test isempty(history)
        @test length(history.steps) == 4
        @test history.steps[2].kwargs.order == 4
        @test occursin("power_series", repr(named))
    end

    @testset "Simplifying a Taylor series within its procedure step" begin
        @variables series_scale
        facts = Relations(equations=(Equation(QExpr(series_scale), 2),))
        target = sin(series_scale * b.a)
        recipe = @procedure begin
            @step power_series at=target order=1 simplify_expanded=true facts=facts
        end
        result, history = recipe(target + b.N)
        @test result == 2 * b.a + b.N
        @test only(history.steps).kwargs.simplify_expanded
        @test only(history.steps).kwargs.facts == facts
    end

    @testset "Only actual fresh scalar replacements define shorthand" begin
        name_frequency = @procedure begin
            @step substitute f => ω
        end
        output, history = name_frequency(H)
        @test output == ω * b.N
        @test isequal(history[ω], f)
        @test haskey(history, ω)
        @test_throws KeyError history[α]
        @test substitute(output, history) == H
        @test occursin("ω", repr(history))
        output2, history2 = name_frequency((f + δ) * b.N)
        @test output2 == (f + δ) * b.N
        @test isempty(history2)
        @test history.steps !== history2.steps
        @test isempty(last(name_frequency(H + ω * b.a)))
        @test isequal(history[ω], f)

        replacements = Dict(f => ω, δ => α)
        both = @procedure begin
            @step substitute replacements
        end
        before = f^2 * b.N + δ * b.a
        result, definitions = both(before)
        @test result == ω^2 * b.N + α * b.a
        @test isequal(definitions[ω], f)
        @test isequal(definitions[α], δ)
        @test substitute(result, definitions) == before
        restore = @procedure begin
            @step substitute definitions
        end
        restored, replay = restore(result)
        @test restored == before
        @test isempty(replay)
        empty!(replacements)
        @test isequal(only(only(definitions.steps).args)[f], ω)
        fixed = @procedure begin
            @step substitute f => 3
        end
        @test isempty(last(fixed(H)))
        ambiguous = @procedure begin
            @step substitute Dict(f => ω, δ => ω)
        end
        @test_throws ArgumentError ambiguous(before)
    end

    @testset "Nested procedures and reverse replay" begin
        templates = (ω => b.N,)
        extract = @procedure begin
            @step parameterize templates... relations=Relations()
        end
        shift_term(A) = A + δ * b.N
        pipeline = @procedure begin
            @step extract
            @step shift_term
            @step parameterize Ω => b.N
        end
        output, history = pipeline(H)
        @test output == Ω * b.N
        @test isequal(collect(keys(history)), [ω, Ω])
        @test isequal(history[Ω], ω + δ)
        @test isequal(history[ω], f)
        @test substitute(output, history) == (f + δ) * b.N
        @test map(step -> step.operation, history.steps) == [parameterize, shift_term, parameterize]
        cyclic = @procedure begin
            @step extract
            @step substitute ω => EC
        end
        @test_throws ArgumentError cyclic(H)
        duplicate = @procedure begin
            @step extract
            @step substitute δ => ω
        end
        @test_throws ArgumentError duplicate(H + δ * b.a)
    end

    @testset "Invalid declarations and return values" begin
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure begin simplify end))
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure begin @step end))
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure begin end))
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure begin
            a = 1
        end))
        for lhs in (:(obj.a), :(items[1]), :((a, obj.b)))
            @test_throws ArgumentError macroexpand(@__MODULE__, :(@procedure begin
                $lhs = (1, 2)
                @step simplify
            end))
        end
        invalid = @procedure begin
            @step terms
        end
        @test_throws ArgumentError invalid(H)
    end
end

module ProcedureModeFixture
using SymbolicQuantumTheory

@algebra ModeCharge begin
    @operator Nc
    @operator S :unitary
    @derived Jp = (S + S') * (1//2)
end
@algebra ModeBoson begin
    @operator a
end
end

@testset "Native procedure control flow" begin
    fixture = ProcedureModeFixture
    Ts = [fixture.ModeCharge(name) for name in (:q1, :q2, :c)]
    Bs = [fixture.ModeBoson(name) for name in (:q1, :q2, :c)]
    amplitude = [1//3, 1//4, 1//5]
    H = sum(4 * q.Nc^2 - 3 * q.Jp for q in Ts) + Ts[1].Nc * Ts[3].Nc + Ts[2].Nc * Ts[3].Nc
    reference = Dict()
    for (q, b, x) in zip(Ts, Bs, amplitude)
        reference[q.Nc] = im*x*(b.a' - b.a)
        reference[q.Jp] = cos(x*(b.a' + b.a))
    end
    @procedure to_boson begin
        to_boson = Dict()
        for i in eachindex(Ts, Bs, amplitude)
            q, b, x = Ts[i], Bs[i], amplitude[i]
            to_boson[q.Nc] = im*x*(b.a' - b.a)
            to_boson[q.Jp] = cos(x*(b.a' + b.a))
        end
        @step substitute to_boson
    end
    result, history = to_boson(H)
    @test result == substitute(H, reference)
    @test only(only(history.steps).args) == reference
    @test isempty(history.algebras)

    calls = Ref(0)
    check(x) = (calls[] += 1; x)
    for mode in (1, 2, 3)
        recipe = @procedure begin
            b = Bs[1]
            for i in 1:3
                if check(i == mode)
                    target = Ts[i].Nc
                    @step substitute target => b.a
                elseif i == 1
                    @step simplify
                else
                    @step expand
                end
            end
            if mode == 1
                keep = Bs[2]
            else
                keep = Bs[3]
            end
            @step substitute Ts[1].Jp => keep.a
        end
        _, hist = recipe(Ts[mode].Nc)
        operations = [i == mode ? substitute : i == 1 ? simplify : expand for i in 1:3]
        @test map(step -> step.operation, hist.steps) == [operations..., substitute]
        @test hist.algebras === (b=Bs[1], keep=Bs[mode == 1 ? 2 : 3])
        recipe(Ts[mode].Nc)
        @test calls[] == 3mode
    end

    @procedure snapshot_rules begin
        rules = Dict()
        for i in 1:2
            rules[Ts[1].Nc] = Bs[i].a
            @step substitute rules
        end
    end
    _, history = snapshot_rules(Ts[1].Nc)
    @test [only(step.args)[Ts[1].Nc] for step in history.steps] == [Bs[1].a, Bs[2].a]

    @procedure counter begin
        total = 0
        for i in 1:3
            total = total + i
        end
        @step substitute Ts[1].Nc => total * Bs[1].a
    end
    @test first(counter(Ts[1].Nc)) == 6 * Bs[1].a

    @test_throws ArgumentError @procedure empty_recipe begin
        for idx in 1:0
            @step expand
        end
    end

    rejected = (
        :(@procedure begin
            for i in 1:3
                temporary = Ts[i]
            end
            @step substitute temporary.Nc => Bs[1].a
        end),
        :(@procedure begin
            if true
                temporary = Ts[1]
            end
            @step substitute temporary.Nc => Bs[1].a
        end),
        :(@procedure begin
            rules = Dict()
            for i in 1:2
                rules[i] = i
                rules = reference
            end
            @step expand
        end),
    )
    for expression in rejected
        @test_throws ArgumentError macroexpand(@__MODULE__, expression)
    end

    line = LineNumberNode(@__LINE__, Symbol(@__FILE__))
    steps = Expr(:block, Expr(:macrocall, Symbol("@step"), line, :expand))
    @testset "Malformed branch syntax" begin
        for branch in (
            Expr(:if, true, only(steps.args)),
            Expr(:if, true, steps, false),
            Expr(:if, true, steps, Expr(:elseif, Expr(:block, line), steps)),
            Expr(:if, true, steps, Expr(:elseif, Expr(:block, line, false, true), steps)),
        )
            declaration = Expr(:macrocall, Symbol("@procedure"), line, Expr(:block, branch))
            @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
        end
    end
end
