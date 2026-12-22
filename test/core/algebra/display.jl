@testset "Core algebra summaries" begin
    H = Space(:core_display)
    gate = Map(Symbol("gate_1%"), H, H)
    reset = Map(:reset, H, H)
    input = Point(H, :input)
    output = Point(H, :output)
    premise = Assumption(2, Nonzero())
    guarded = RewriteRule(gate ∘ reset, reset; premises=(premise,))
    direct = evaluate(reset, input) => output
    opaque = ParametricRule(_ -> error("display invoked a rule matcher"),
                            _ -> error("display invoked a rule builder"))
    algebra = Algebra(H; products=(guarded,), actions=(direct, opaque))

    compact = repr(algebra)
    plain = repr(MIME"text/plain"(), algebra)
    latex = repr(MIME"text/latex"(), algebra)
    @test occursin("Algebra", compact) && occursin("core_display", compact)
    @test !occursin('\n', compact)
    @test repr(MIME"text/plain"(), algebra; context=:compact => true) == compact
    @test occursin("reset", plain) && occursin("gate_1%", plain)
    @test occursin("input", plain) && occursin("output", plain)
    @test occursin(r"(?i)parametric", plain)
    @test occursin(r"(?i)requires.*nonzero", plain)
    @test startswith(latex, raw"$$") && endswith(latex, raw"$$")
    @test occursin(raw"gate\_1\%", latex)
    @test occursin("reset", latex)

    empty = Algebra()
    @test occursin("Algebra", repr(empty))
    @test occursin("Algebra", repr(MIME"text/plain"(), empty))
    empty_math = repr(MIME"text/latex"(), empty)
    @test startswith(empty_math, raw"$$") && endswith(empty_math, raw"$$")

    large = Algebra(; actions=ntuple(_ -> opaque, 30))
    @test ncodeunits(repr(large)) < 200
    @test length(split(repr(MIME"text/plain"(), large), '\n')) < 30
end
