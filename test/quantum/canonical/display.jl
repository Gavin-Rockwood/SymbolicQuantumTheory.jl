using Symbolics: @variables

@testset "Canonical Dirac display" begin
    H = HilbertSpace(:display; dimension=2)
    up = ket(:up, H)
    other = bra(:other, H)
    latex(expr) = repr(MIME"text/latex"(), expr)
    @test latex(up) == raw"$\lvert\mathrm{up}\rangle$"
    @test latex(up') == raw"$\langle\mathrm{up}\rvert$"
    @test latex(other) == raw"$\langle\mathrm{other}\rvert$"
    @test latex(other') == raw"$\lvert\mathrm{other}\rangle$"
    @test latex(up * up') == raw"$\lvert\mathrm{up}\rangle\,\langle\mathrm{up}\rvert$"
    @test latex(up' * other') == raw"$\langle\mathrm{up}\mid\mathrm{other}\rangle$"
    arrow = ket(Symbol("↑"), H)
    @test latex(arrow) == raw"$\lvert\uparrow\rangle$"
    @test latex(operator(:J₊, H)) == raw"$\mathrm{J}_{+}$"
    @variables ℏ
    symbolic = latex(ℏ^2 * up)
    @test occursin('^', symbolic)
    @test occursin(raw"\lvert\mathrm{up}\rangle", symbolic)
    @test !occursin(raw"\texttt", symbolic)
    @test latex(2 * up) == raw"$2\,\lvert\mathrm{up}\rangle$"
    @test latex(up + other') ==
          raw"$\left(\lvert\mathrm{up}\rangle + \lvert\mathrm{other}\rangle\right)$"
    @test occursin(raw"^{\dagger}", latex((up * up')'))
    @test occursin(raw"\mathrm{up\_1\%}", latex(ket(Symbol("up_1%"), H)))
    @test occursin(raw"\texttt{unsafe\{\$", latex(QExpr(Symbol("unsafe{\$"))))
    @test sprint(show, up) == "up"
end
