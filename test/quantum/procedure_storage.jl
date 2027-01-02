module ProcedureStorageTests

using Test
using SymbolicQuantumTheory
using SymbolicQuantumTheory: compile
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

@testset "Stored series simplification keywords" begin
    q = Transmon(:stored_series)
    @variables scale
    facts = Relations(equations=(Equation(QExpr(scale), 3),))
    recipe = @procedure begin
        @step power_series order=1 simplify_expanded=true facts=facts
    end
    io = IOBuffer()
    save_procedure(io, recipe)
    restored = load_procedure(seekstart(io); bindings=(; facts))
    result, history = restored(sin(scale * q.N))
    @test result == 3 * q.N
    @test only(history.steps).kwargs.simplify_expanded
    @test only(history.steps).kwargs.facts == facts
end

@testset "Stored inline steps" begin
    q, r = Transmon(:offset_q), Transmon(:offset_r)
    H = q.N + r.N + 7
    calls = Ref(0)
    inputs = QExpr[]
    function capture(current, shift)
        calls[] += 1
        push!(inputs, current)
        return current + shift * qidentity(current)
    end
    amount = 3
    @procedure remove_offset begin
        @step simplify
        @step current -> capture(current, amount)
        @step current -> set_zero(current, qidentity(current); exact=true)
    end
    @test calls[] == 0
    @test procedure_bindings(remove_offset) == [:capture, :amount]
    io = IOBuffer()
    save_procedure(io, remove_offset)
    yaml = String(take!(io))
    @test occursin("version: 2", yaml)
    @test procedure_tree(IOBuffer(yaml)) == procedure_tree(remove_offset)
    restored = load_procedure(IOBuffer(yaml); bindings=(; capture, amount))
    @test calls[] == 0
    for procedure in (remove_offset, restored)
        result, history = procedure(H)
        @test result == q.N + r.N
        @test length(history.steps) == 3
    end
    @test calls[] == 2
    @test inputs == [simplify(H), simplify(H)]
    legacy_inline = replace(yaml, "qidentity" => "qeye")
    replay = load_procedure(IOBuffer(legacy_inline); bindings=(; capture, amount))
    @test calls[] == 2
    @test first(replay(H)) == q.N + r.N
    composed = @procedure begin
        @step remove_offset
        @step current -> current + amount * qidentity(current)
    end
    @test first(composed(H)) == q.N + r.N + amount * qidentity(H)
    @test_throws ArgumentError load_procedure(IOBuffer(replace(yaml, "version: 2" => "version: 1")); bindings=(; capture, amount))
    @test_throws ArgumentError load_procedure(IOBuffer(replace(yaml, "argument:" => "unsupported:")); bindings=(; capture, amount))
    @test_throws ArgumentError load_procedure(IOBuffer(replace(yaml, "capture(current" => "Base.eval(current")); bindings=(; capture, amount))
    @test calls[] == 4
    native = @procedure begin
        @step h -> begin
            x = simplify(h)
            set_zero(x, qidentity(x); exact=true)
        end
    end
    @test first(native(H)) == q.N + r.N
    @test_throws ArgumentError save_procedure(IOBuffer(), native)

    @procedure loop_offsets begin
        for i in 1:3
            @step current -> current + i * qidentity(current)
        end
    end
    loop_io = IOBuffer()
    save_procedure(loop_io, loop_offsets)
    loaded_loop = load_procedure(seekstart(loop_io))
    @test first(loaded_loop(q.N)) == first(loop_offsets(q.N))
    @test coefficient(first(loaded_loop(q.N)), q.I) == 6

    for version in (1, 2)
        old = """
        format: sqt-procedure
        version: $version
        name: old_identity
        bindings: [qeye]
        steps:
          - step: qeye
        """
        @test isempty(procedure_bindings(IOBuffer(old)))
        @test first(load_procedure(IOBuffer(old))(H)) == qidentity(H)
        @test_throws ArgumentError procedure_tree(IOBuffer(replace(old, "[qeye]" => "[other]")))
    end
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
    path = joinpath(@__DIR__, "..", "fixtures", "procedures", "transmon_procedure.yaml")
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

@testset "Replay held time evolution" begin
    sqt = SymbolicQuantumTheory
    @variables t stop A amplitude
    space = HilbertSpace(:procedure_pulse; dimension=2)
    D, X = operator(:D, space), operator(:X, space)
    dm, xm = [1 0; 0 -1], [0 1; 1 0]
    operators = Dict(D => dm, X => xm)
    H = D + A^2 * t * X

    # Bind the Hamiltonian's t while also using it as a free lower limit.
    hold = @procedure begin
        @step propagator (t, stop) time=t hbar=1
    end
    buffer = IOBuffer()
    save_procedure(buffer, hold)
    hold_replay = load_procedure(seekstart(buffer); bindings=(; t, stop))
    first_hold, _ = hold_replay(H)
    second_hold, _ = hold_replay(H)
    first_local = only(first_hold.arguments).index
    second_local = only(second_hold.arguments).index
    @test isequal(first_hold, second_hold)
    @test !isequal(first_local, second_local)
    @test !isequal(first_local, t)
    @test sqt.binding_occurs(first_local, only(first_hold.arguments).body)
    @test !sqt.binding_occurs(t, only(first_hold.arguments).body)
    @test sqt.binding_occurs(t, first_hold)

    same_name = sqt.Symbolics.variable(:t; T=Int)
    @test string(same_name) == string(t) && !isequal(same_name, t)
    mixed_clocks = @procedure begin
        @step propagator (0, stop) time=same_name
    end
    buffer = IOBuffer()
    save_procedure(buffer, mixed_clocks)
    loaded_clocks = load_procedure(seekstart(buffer); bindings=(; stop, same_name))
    clocks_result, _ = loaded_clocks(t * D + same_name * X)
    clocks_body = only(clocks_result.arguments).body
    @test sqt.binding_occurs(t, clocks_body)
    @test !sqt.binding_occurs(same_name, clocks_body)
    @test sqt.binding_occurs(only(clocks_result.arguments).index, clocks_body)

    @procedure pulse_recipe begin
        @step substitute A^2 => amplitude
        @step propagator (t, stop) time=t hbar=1
        @step magnus order=2 generator=true
        @step factor_integrals
        @step evaluate_integrals
    end
    buffer = IOBuffer()
    save_procedure(buffer, pulse_recipe)
    text = String(take!(buffer))
    @test procedure_bindings(IOBuffer(text)) == [:A, :amplitude, :t, :stop]
    @test procedure_tree(IOBuffer(text)) == procedure_tree(pulse_recipe)
    @test_throws ArgumentError load_procedure(IOBuffer(text); bindings=(; A, amplitude, stop))
    pulse_replay = load_procedure(IOBuffer(text); bindings=(; A, amplitude, t, stop))

    original, original_history = pulse_recipe(H)
    restored, history = pulse_replay(H)
    @test restored isa QExpr && isequal(restored, original)
    @test isequal(history[amplitude], original_history[amplitude])
    @test isequal(history[amplitude], A^2)
    @test map(step -> step.operation, history.steps) ==
          [substitute, propagator, magnus, factor_integrals, evaluate_integrals]
    @test Set(sqt.procedure_variables(restored)) == Set((t, stop, amplitude))

    restored_plan = compile(substitute(restored, history), space, operators;
                            free_parameters=[t, stop, A])
    for (a, b, drive) in ((0.37, 1.83, 0.35), (1.83, 0.37, 0.2), (0.7, 0.7, 0.2))
        expected = -im * ((b - a) * dm + drive^2 * (b^2 - a^2) / 2 * xm) +
                   drive^2 * (b - a)^3 / 12 * (dm * xm - xm * dm)
        @test restored_plan(a, b, drive) ≈ expected atol=1e-12
    end

    dyson_recipe = @procedure begin
        @step propagator (t, stop) time=t
        @step dyson order=2
        @step evaluate_integrals
    end
    buffer = IOBuffer()
    save_procedure(buffer, dyson_recipe)
    dyson_replay = load_procedure(seekstart(buffer); bindings=(; t, stop))
    replayed, dyson_history = dyson_replay(H)
    expected = evaluate_integrals(dyson(propagator(H, (t, stop); time=t); order=2))
    @test isequal(replayed, expected)
    @test map(step -> step.operation, dyson_history.steps) == [propagator, dyson, evaluate_integrals]
end

@testset "Validate the exact older evolution binding list" begin
    @variables t stop
    legacy = """
    format: sqt-procedure
    version: 1
    bindings: [propagator, t, stop, magnus, factor_integrals, evaluate_integrals]
    steps:
      - step: propagator
        args: ['(t, stop)']
        kwargs:
          time: t
      - step: magnus
        kwargs:
          order: '2'
          generator: 'true'
      - step: factor_integrals
      - step: evaluate_integrals
    """
    @test procedure_bindings(IOBuffer(legacy)) == [:t, :stop]
    loaded = load_procedure(IOBuffer(legacy); bindings=(; t, stop))
    H = Transmon.N + t * Transmon.Jp
    @test first(loaded(H)) == evaluate_integrals(magnus(propagator(H, (t, stop); time=t);
                                                        generator=true, order=2))
    buffer = IOBuffer()
    save_procedure(buffer, loaded)
    @test procedure_bindings(seekstart(buffer)) == [:t, :stop]
    @test procedure_tree(seekstart(buffer)) == procedure_tree(IOBuffer(legacy))
    for mismatched in ("[propagator, t, stop, magnus, evaluate_integrals]",
                       "[propagator, t, stop, magnus, factor_integrals, evaluate_integrals, stray]",
                       "[propagator, t, stop, magnus, factor_integrals, evaluate_integrals, dyson]",
                       "[propagator, stop, t, magnus, factor_integrals, evaluate_integrals]",
                       "[t, stop, t]")
        invalid = replace(legacy, "[propagator, t, stop, magnus, factor_integrals, evaluate_integrals]" => mismatched)
        @test_throws ArgumentError load_procedure(IOBuffer(invalid); bindings=(; t, stop))
    end
    invalid = replace(legacy, "time: t" => "time: 'Base.identity(t)'")
    @test_throws ArgumentError load_procedure(IOBuffer(invalid); bindings=(; t, stop))
end

@testset "Stored control flow builds ordered steps" begin
    Ts = [Transmon(:first), Transmon(:second), Transmon(:third)]
    Bs = [Boson(:first), Boson(:second), Boson(:third)]
    template = :(@procedure begin
        rules = Dict()
        for i in 1:3
            rules[Ts[i].N] = Bs[i].a
            rules[Ts[i].Jp] = cos(Bs[i].a' + Bs[i].a)
        end
        @step substitute rules
        for i in eachindex(Ts, Bs)
            @step power_series at=rules[Ts[i].Jp] order=4
        end
    end)
    @test procedure_bindings(template) == [:Ts, :Bs]
    input = sum(4 * q.N^2 - 3 * q.Jp for q in Ts)
    replacements = Dict(source.N => target.a for (source, target) in zip(Ts, Bs))
    for (source, target) in zip(Ts, Bs)
        replacements[source.Jp] = cos(target.a' + target.a)
    end
    reference = substitute(input, replacements)
    for source in Ts
        reference = power_series(reference; at=replacements[source.Jp], order=4)
    end
    recipe = load_procedure(template; bindings=(; Ts, Bs))
    result, log = recipe(input)
    @test result == reference
    @test length(log.steps) == 4
    @test only(log.steps[1].args) == replacements
    @test [step.kwargs.at for step in log.steps[2:end]] == [replacements[q.Jp] for q in Ts]
    @test isempty(log.algebras)

    events = Symbol[]
    mark(label, output) = (push!(events, label); output)
    observe(x; rules) = x
    branch = :(@procedure replay(q) begin
        for i in 1:0
            unused = mark(:empty, i)
        end
        rules = Dict()
        rules[q.N] = 2 * q.N
        @step observe rules=rules
        if mark(:condition, flag)
            selected = q
            scratch = q
            rules[q.N] = mark(:rewrite, 3 * q.N)
        elseif flag < threshold && mark(:elseif, true)
            selected = q
            rules[q.N] = 4 * q.N
        else
            selected = q
        end
        @step substitute rules
    end)
    @test procedure_bindings(branch) == [:mark, :observe, :flag, :threshold]
    @test_throws ArgumentError load_procedure(branch; bindings=(; mark, observe, flag=true))
    @test isempty(events)
    for (flag, threshold, scale, expected_events) in
        ((true, false, 3, [:condition, :rewrite]), (false, true, 4, [:condition, :elseif]),
         (false, false, 2, [:condition]))
        replay = load_procedure(branch; bindings=(; mark, observe, flag, threshold))
        empty!(events)
        for _ in 1:2
            empty!(events)
            q = first(Ts)
            result, log = replay(q.N, q)
            @test result == scale * q.N
            @test log.steps[1].kwargs.rules == Dict(q.N => 2 * q.N)
            @test log.steps[2].args == (Dict(q.N => scale * q.N),)
            @test keys(log.algebras) == (:selected,)
            @test log.algebras.selected == q
            @test events == expected_events
        end
    end
end

@testset "Reject invalid stored control flow before execution" begin
    calls = Ref(0)
    record() = (calls[] += 1)
    external = Dict()
    for source in (
        :(@procedure begin
            value = record()
            if false
                wrong = Base.sin(1)
            end
            @step simplify
        end),
        :(@procedure begin
            value = record()
            for i in 1:0
                wrong = Base.sin(1)
            end
            @step simplify
        end),
        :(@procedure begin
            value = record()
            external[1] = 1
            @step simplify
        end),
        :(@procedure begin
            value = record()
            rules = Dict()
            for i in 1:2
                rules[i] = i
                rules = external
            end
            @step simplify
        end),
        :(@procedure begin
            value = record()
            for i in record()
                @step simplify
            end
        end),
        :(@procedure begin
            value = record()
            for i in 1:1
                local_name = i
            end
            @step simplify local_name
        end),
        :(@procedure begin
            value = record()
            if false
                mutation = setindex!(external, 1, 1)
            end
            @step simplify
        end),
    )
        @test_throws ArgumentError load_procedure(source; bindings=(; record, external))
        @test calls[] == 0
        @test isempty(external)
    end

    for source in (
        :(@procedure begin
            for i in eachindex(left, right)
                @step simplify
            end
        end),
        :(@procedure begin
            for i in lower:upper
                @step simplify
            end
        end),
        :(@procedure begin
            for i in 1:300
                for j in 1:300
                    @step simplify
                end
            end
        end),
        :(@procedure begin
            if flag
                @step simplify
            end
        end),
        :(@procedure empty_recipe begin
            for i in 3:1
                @step simplify
            end
        end),
        :(@procedure begin
            @step substitute large
        end),
    )
        bindings = (; left=(1, 2), right=[1], lower=typemin(Int), upper=typemax(Int),
                    flag=1, large=Dict(i => i for i in 1:16384))
        @test_throws ArgumentError load_procedure(source; bindings)
    end
end

end
