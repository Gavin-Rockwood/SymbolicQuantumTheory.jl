module ProcedureYAMLBosonFixture
using SymbolicQuantumTheory

@algebra Boson begin
    @operator a B
    @derived N = a' * a
    @order a' a
    @commutators begin
        [a, a'] => 1
    end
    @basis number(n ∈ ℕ₀) begin
        @eigen N => n
        @action a => sqrt(n) * number(n - 1)
        @action a' => sqrt(n + 1) * number(n + 1)
    end
end
end

@testset "Structured YAML multimode replay" begin
    fixture = ProcedureModeFixture
    path = joinpath(@__DIR__, "..", "fixtures", "procedures", "multimode_procedure.yaml")
    tree = procedure_tree(path)
    @test procedure_bindings(path) == [:Ts, :Bs, :nzpfs, :ϕzpfs, :collect_terms, :facts]
    for count in 1:3, collect_terms in (false, true)
        names = (:left, :right, :coupler)[1:count]
        Ts = [fixture.ModeCharge(name) for name in names]
        Bs = [ProcedureYAMLBosonFixture.Boson(name) for name in names]
        nzpfs = fill(1//3, count)
        ϕzpfs = fill(1//5, count)
        facts = Relations()
        inputs = (; Ts, Bs, nzpfs, ϕzpfs, collect_terms, facts)
        H = sum(4 * q.Nc^2 - 3 * q.Jp for q in Ts)
        if count > 1
            H += Ts[1].Nc * Ts[end].Nc
        end

        rules = Dict()
        for i in eachindex(Ts, Bs, nzpfs, ϕzpfs)
            rules[Ts[i].Nc] = im * nzpfs[i] * (Bs[i].a' - Bs[i].a)
            rules[Ts[i].Jp] = cos(ϕzpfs[i] * (Bs[i].a' + Bs[i].a))
        end
        expected = substitute(H, rules)
        for q in Ts
            expected = power_series(expected; at=rules[q.Jp], order=4)
        end
        collect_terms && (expected = simplify(expand(expected), facts))

        loaded = load_procedure(path; bindings=inputs)
        buffer = IOBuffer()
        save_procedure(buffer, loaded)
        @test procedure_tree(seekstart(buffer)) == tree
        plans = (loaded, load_procedure(tree; bindings=inputs),
                 load_procedure(seekstart(buffer); bindings=inputs))
        for procedure in plans
            result, history = procedure(H)
            @test isequal(result, expected)
            @test isempty(history.algebras)
            @test length(history.steps) == 1 + count + (collect_terms ? 2 : 0)
            @test history.steps[1].operation === substitute
            @test only(history.steps[1].args) == rules
            for (i, q) in enumerate(Ts)
                @test history.steps[i+1].operation === power_series
                @test history.steps[i+1].kwargs == (; at=rules[q.Jp], order=4)
            end
            if collect_terms
                @test history.steps[end-1].operation === expand
                @test history.steps[end].operation === simplify
            end
        end
        wrong_axes = merge(inputs, (; nzpfs=[nzpfs; 1]))
        @test_throws ArgumentError load_procedure(path; bindings=wrong_axes)
    end
end

@testset "Structured elseif, lazy evaluation, and version validation" begin
    source = """
    format: sqt-procedure
    version: 2
    name: choose
    bindings: [first_branch, capture, second_branch, scale]
    steps:
      - if: "first_branch"
        then:
          - let: value
            value: "capture(2)"
        elseif:
          - if: "second_branch"
            then:
              - let: value
                value: "capture(3)"
        else:
          - let: value
            value: "capture(5)"
      - step: scale
        args: [value]
    """
    q = ProcedureModeFixture.ModeCharge(:choice)
    calls = Int[]
    capture(x) = (push!(calls, x); x)
    scale(expr, x) = x * expr
    tree = procedure_tree(IOBuffer(source))
    @test isempty(calls)
    for (first_branch, second_branch, expected) in ((true, true, 2), (false, true, 3), (false, false, 5))
        empty!(calls)
        inputs = (; first_branch, second_branch, capture, scale)
        loaded = load_procedure(IOBuffer(source); bindings=inputs)
        @test calls == [expected]
        @test first(loaded(q.Nc)) == expected * q.Nc
        serialized = IOBuffer()
        save_procedure(serialized, loaded)
        @test procedure_tree(seekstart(serialized)) == tree
        @test calls == [expected]
    end
    invalid = (
        replace(source, "version: 2" => "version: 1"),
        replace(source, "then:" => "then: 7", count=1),
        replace(source, "elseif:" => "elseif: 7", count=1),
        replace(source, "else:" => "else: 7", count=1),
        replace(source, "capture(5)" => "eval(5)"),
        replace(source, "version: 2" => "version: 2\nversion: 2"),
    )
    empty!(calls)
    for bad in invalid
        @test_throws ArgumentError load_procedure(IOBuffer(bad);
            bindings=(; first_branch=true, second_branch=false, capture, scale))
        @test isempty(calls)
    end
end
