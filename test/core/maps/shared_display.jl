module SharedDisplayTest

using Test

const source_root = joinpath(@__DIR__, "..", "..", "..", "src")
include(joinpath(source_root, "core", "core.jl"))
include(joinpath(source_root, "display", "display.jl"))

@testset "Shared display without quantum mechanics" begin
    @test !isdefined(@__MODULE__, :QuantumFormalism)
    A, B, C = Space.((:input_space, :middle_space, :output_space))
    f, g = Map(:send_value, A, B), Map(:read_value, B, C)
    composite = g ∘ f
    plain = repr(MIME"text/plain"(), composite)
    @test occursin("read_value", plain) && occursin("send_value", plain)
    @test occursin("input_space → output_space", plain)

    latex = repr(MIME"text/latex"(), composite)
    @test occursin(r"^\$\$[^$]+\$\$$", latex)
    @test occursin(raw"\circ", latex) && occursin(raw"\longrightarrow", latex)

    path = diagram(composite)
    @test path.paths == ((f, g),)
    @test occursin(raw"middle\_space", repr(MIME"text/latex"(), path))
    @test occursin(raw"\begin{tikzcd}", tikz(path))

    pair = productpoint(Point(A, :left), Point(B, :right))
    trace = diagram(Map(:combine, A × B, C), pair)
    @test occursin(r"left.*right.*\\mapsto"s, repr(MIME"text/latex"(), trace))

    view = structure_diagram(composite)
    chart = repr(MIME"text/vnd.mermaid"(), view)
    @test chart == mermaid(view)
    @test occursin("flowchart", chart) && occursin("input_space", chart)
end

end
