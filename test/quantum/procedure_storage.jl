module ProcedureStorageTests

using Test
using SymbolicQuantumTheory
using Symbolics: @variables

@algebra Transmon begin
    @operator N :hermitian
    @operator Jp :hermitian
end

@algebra Boson begin
    @operator a
    @derived N = a' * a
    @commutators begin
        [a, a'] => 1
    end
    @order a' a
end

@testset "Procedure source and bindings" begin
    q = Transmon(:source)
    anonymous = @procedure begin
        @step expand
        @step simplify
    end
    tree = procedure_tree(anonymous)
    @test tree isa Expr
    @test tree.head === :macrocall && tree.args[1] === Symbol("@procedure")
    @test isempty(procedure_bindings(anonymous))
    @test first(load_procedure(tree)(q.N)) == q.N

    group_terms = @procedure begin
        @step collect_like_coefficients
    end
    stored = IOBuffer()
    save_procedure(stored, group_terms)
    @test isempty(procedure_bindings(seekstart(stored)))
    @test first(load_procedure(seekstart(stored))(2 * q.N - 2 * q.Jp)) == 2 * (q.N - q.Jp)

    # Saving a declaration must not evaluate any of its calls again.
    calls = Ref(0)
    capture(x) = (calls[] += 1; x)
    factor = 2
    @procedure scale_charge begin
        scale = capture(factor)
        @step substitute q.N => scale * q.N
    end
    source = procedure_tree(scale_charge)
    @test source.args[3] === :scale_charge
    @test procedure_bindings(scale_charge) == procedure_bindings(source) == [:capture, :factor, :q]
    io = IOBuffer()
    save_procedure(io, scale_charge)
    @test calls[] == 1
    @test_throws ArgumentError load_procedure(source; bindings=(; capture, factor))
    @test calls[] == 1
    rebound = load_procedure(seekstart(io); bindings=(; capture, factor=3, q))
    @test calls[] == 2
    @test first(scale_charge(q.N)) == 2 * q.N
    @test first(rebound(q.N)) == 3 * q.N
    @test calls[] == 2

    # Mutate a nested expression in each direction across the API boundary.
    restored = load_procedure(source; bindings=(; capture, factor, q))
    empty!(source.args[end].args)
    @test procedure_tree(scale_charge) == procedure_tree(restored)
    snapshot = procedure_tree(restored)
    empty!(snapshot.args[end].args)
    @test procedure_tree(restored) != snapshot
    @test first(restored(q.N)) == 2 * q.N
end

@testset "Stored procedures with algebra inputs" begin
    pipeline = @procedure (q1, q2) begin
        b1, b2 = Boson(:b1), Boson(:b2)
        substitutions = Dict(q1.N => b1.a', q2.N => b2.a)
        @step substitute substitutions
    end
    source = procedure_tree(pipeline)
    @test procedure_bindings(source) == [:Boson]
    # Boson is visible in this module but must be supplied explicitly.
    @test_throws ArgumentError load_procedure(source)
    mktempdir() do dir
        path = joinpath(dir, "pair.yaml")
        save_procedure(path, source)
        @test procedure_tree(path) == source
        @test procedure_bindings(path) == [:Boson]
        loaded = load_procedure(path; bindings=Dict(:Boson => Boson))
        empty!(source.args[end].args)
        for (l, r) in ((:left, :right), (:first, :second))
            left, right = Transmon(l), Transmon(r)
            result, log = loaded(left.N * right.N, left, right)
            @test keys(log.algebras) == (:b1, :b2)
            @test result == log.algebras.b1.a' * log.algebras.b2.a
        end
        @test_throws ArgumentError loaded(Transmon.N, Transmon)
    end

    # An input-dependent helper runs once per invocation. A custom step
    # can be rebound by the loading session without changing the source.
    calls = Ref(0)
    choose(x) = (calls[] += 1; x.N)
    combine(A, op) = A + op
    @procedure apply_charge(q) begin
        number = choose(q)
        @step combine number
    end
    io = IOBuffer()
    save_procedure(io, apply_charge)
    @test procedure_bindings(apply_charge) == [:choose, :combine]
    @test_throws ArgumentError load_procedure(seekstart(io); bindings=(; choose))
    loaded = load_procedure(seekstart(io); bindings=(; choose, combine=*))
    @test calls[] == 0
    for name in (:first, :second)
        q = Transmon(name)
        @test first(loaded(q.N, q)) == q.N * q.N
    end
    @test calls[] == 2
end

@testset "Reject invalid declarations before evaluating bindings" begin
    calls = Ref(0)
    record() = (calls[] += 1)
    for expression in (:(Base.sin(1)), :(let y = 1; y end), :(@time 1),
                       :([i for i in 1:3]), :((identity(identity))(1)))
        tree = :(@procedure begin
            captured = record()
            nested = 1 + $expression
            @step simplify
        end)
        @test_throws ArgumentError procedure_bindings(tree)
        @test_throws ArgumentError load_procedure(tree; bindings=(; record))
    end
    @test calls[] == 0
    @test_throws ArgumentError load_procedure(:(1 + 2))
    @test_throws ArgumentError load_procedure(:(@procedure begin @step unknown_transform end))

    # These are data errors even when the fragment itself is valid Julia.
    yaml = """
    format: sqt-procedure
    version: 1
    bindings: []
    steps:
      - let: value
        value: '1'
      - step: simplify
    """
    @test first(load_procedure(IOBuffer(yaml))(Transmon.N)) == Transmon.N
    for invalid in ("version: 1" => "version: 9", "bindings: []" => "bindings: [unused]",
                    "version: 1" => "version: 1\nversion: 1",
                    "'1'" => "'2 * (@eval 3)'",
                    "'1'" => "'1; 2'", "'1'" => "'Base.sin(1)'", "simplify" => "unknown_transform")
        @test_throws ArgumentError load_procedure(IOBuffer(replace(yaml, invalid)))
    end

    mktempdir() do dir
        path = joinpath(dir, "existing.yaml")
        write(path, yaml)
        invalid = :(@procedure begin
            value = 2 * (@eval 3)
            @step simplify
        end)
        @test_throws ArgumentError save_procedure(path, invalid)
        @test read(path, String) == yaml
    end
end

@testset "Load the transmon notebook recipe with fresh bindings" begin
    path = joinpath(@__DIR__, "..", "..", "examples", "transmon_procedure.yaml")
    @variables EC EJ ω α
    facts = Relations(positive=(EC, EJ))
    @test_throws ArgumentError load_procedure(path; bindings=(; EC, EJ, ω, α, facts))
    recipe = load_procedure(path; bindings=(; Boson, EC, EJ, ω, α, facts))
    @test procedure_bindings(recipe) == [:Boson, :EC, :EJ, :ω, :α, :facts]
    q = Transmon(:new_device)
    H = 4EC * q.N^2 - EJ * q.Jp
    output, history = recipe(H, q)
    @test keys(history.algebras) == (:b,)
    @test length(history.steps) == 7
    @test isequal(history[ω], sqrt(8EC * EJ) - EC)
    @test isequal(history[α], -EC)
    b = history.algebras.b
    restored = simplify(substitute(output, history), facts)
    @test isequal(coefficient(restored, b.N), history[ω])
    @test isequal(coefficient(restored, b.a'^2 * b.a^2), -EC / 2)
end

end
