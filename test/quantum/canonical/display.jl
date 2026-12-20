using Symbolics: @variables, Num, Symbolics

@testset "Canonical Dirac display" begin
    H = HilbertSpace(:display; dimension=2)
    up = ket(:up, H)
    other = bra(:other, H)
    latex(expr) = repr(MIME"text/latex"(), expr)
    @test latex(up) == raw"$$\lvert\mathrm{up}\rangle$$"
    for display in (up, generate_map(up), diagram(generate_map(up)))
        @test occursin(r"^\$\$[^$]+\$\$$", latex(display))
    end
    @test latex(up') == raw"$$\langle\mathrm{up}\rvert$$"
    @test latex(other) == raw"$$\langle\mathrm{other}\rvert$$"
    @test latex(other') == raw"$$\lvert\mathrm{other}\rangle$$"
    @test latex(up * up') == raw"$$\lvert\mathrm{up}\rangle\,\langle\mathrm{up}\rvert$$"
    @test latex(up' * other') == raw"$$\langle\mathrm{up}\mid\mathrm{other}\rangle$$"
    arrow = ket(Symbol("↑"), H)
    @test latex(arrow) == raw"$$\lvert\uparrow\rangle$$"
    @test latex(operator(:J₊, H)) == raw"$$\mathrm{J}_{+}$$"
    @variables ℏ
    symbolic = latex(ℏ^2 * up)
    @test occursin('^', symbolic)
    @test occursin(raw"\lvert\mathrm{up}\rangle", symbolic)
    @test !occursin(raw"\texttt", symbolic)
    @test latex(2 * up) == raw"$$2\,\lvert\mathrm{up}\rangle$$"
    @test latex(up + other') ==
          raw"$$\left(\lvert\mathrm{up}\rangle + \lvert\mathrm{other}\rangle\right)$$"
    @test occursin(raw"^{\dagger}", latex((up * up')'))
    @test occursin(raw"\mathrm{up\_1\%}", latex(ket(Symbol("up_1%"), H)))
    @test occursin(raw"\texttt{unsafe\{\$", latex(QExpr(Symbol("unsafe{\$"))))
    @test sprint(show, up) == "up"
end

@testset "Exact scalars, signs, and grouping in quantum display" begin
    H = HilbertSpace(:coefficients)
    ψ, ϕ = ket(:ψ, H), ket(:ϕ, H)
    latex(expr) = repr(MIME"text/latex"(), expr)

    @test latex(QExpr(0 // 1 * im)) == raw"$$0$$"
    @test latex(QExpr(-1 // 1 + (0 // 1) * im)) == raw"$$-1$$"
    @test latex(QExpr(-im)) == raw"$$-\mathrm{i}$$"
    @test latex(QExpr((3 // 2) * im)) == raw"$$\frac{3\mathrm{i}}{2}$$"
    @test latex(QExpr(1 // 2 - (1 // 2) * im)) == raw"$$\frac{1}{2} - \frac{\mathrm{i}}{2}$$"
    radical = Num(Symbolics.term(sqrt, 1 // 2))
    @test latex(QExpr(im * radical)) == raw"$$\mathrm{i}\sqrt{\frac{1}{2}}$$"
    @test latex(QExpr(-im * radical)) == raw"$$-\mathrm{i}\sqrt{\frac{1}{2}}$$"
    @test latex(ψ + (-im * radical) * ϕ) ==
          raw"$$\left(\lvert\mathrm{ψ}\rangle - \mathrm{i}\sqrt{\frac{1}{2}}\,\lvert\mathrm{ϕ}\rangle\right)$$"
    @test latex(QExpr(0.5)) == raw"$$0.5$$"
    @test latex(QExpr(1.2e-6)) == raw"$$1.2\times 10^{-6}$$"
    @test latex(1 * ψ) == latex(ψ)
    @test latex((-1) * ψ) == latex(-ψ)
    @test latex(ψ - ϕ) == raw"$$\left(\lvert\mathrm{ψ}\rangle - \lvert\mathrm{ϕ}\rangle\right)$$"
    @test latex(ψ + (-1 // 2) * ϕ) ==
          raw"$$\left(\lvert\mathrm{ψ}\rangle - \frac{1}{2}\,\lvert\mathrm{ϕ}\rangle\right)$$"
    @test latex(2 * ψ * 3) == raw"$$2 \cdot 3\,\lvert\mathrm{ψ}\rangle$$"
    @test latex(-(QExpr(1 + im))) == raw"$$-\left(1 + \mathrm{i}\right)$$"
    @test latex(QExpr(zero(Kets(H)))) == raw"$$0$$"
    @test latex(operator(identitymap(H))) == raw"$$\mathrm{I}$$"
end

@testset "Labelled joint display keeps the scalar in front" begin
    @algebra DisplayQubit begin
        @basis state(n ∈ 0:1) begin end
    end
    q1, q2 = DisplayQubit(:q1), DisplayQubit(:q2)
    a = q1.state(0) * q2.state(0)
    b = q1.state(1) * q2.state(1)
    amplitude = 1 // 2 + (1 // 2) * im
    P = q1.state(0) * q1.state(0)'
    projected = simplify(P * (amplitude * (a + b)))
    latex(expr) = repr(MIME"text/latex"(), expr)
    coefficient = raw"\left(\frac{1}{2} + \frac{\mathrm{i}}{2}\right)"
    @test latex(projected) == raw"$$" * coefficient *
          raw"\,\lvert{0}\rangle_{\mathrm{state},\mathrm{q1}}\,\lvert{0}\rangle_{\mathrm{state},\mathrm{q2}}$$"
    scaled_map = generate_map(amplitude * operator(:A, q1.space))
    @test occursin(coefficient * raw"\,\mathrm{A}", latex(scaled_map))
    @test occursin(coefficient, tikz(diagram(scaled_map; backend=:tikz)))
    @test latex(operator(:J₊, q1.space) * operator(:J₋, q2.space)) ==
          raw"$${\mathrm{J}_{+}}_{\mathrm{q1}}\,{\mathrm{J}_{-}}_{\mathrm{q2}}$$"
end

@testset "Named basis labels distinguish Dirac expressions" begin
    @algebra DisplayBases begin
        @basis z(n ∈ 0:1) begin end
        @basis x(n ∈ 0:1) begin end
    end
    z, x = DisplayBases.z(0), DisplayBases.x(0)
    general = ket((0,), DisplayBases.space)
    latex(expr) = repr(MIME"text/latex"(), expr)
    plain(expr) = repr(MIME"text/plain"(), expr)
    @test latex(general) == raw"$$\lvert{0}\rangle$$"
    @test latex(z) == raw"$$\lvert{0}\rangle_{\mathrm{z}}$$"
    @test latex(x) == raw"$$\lvert{0}\rangle_{\mathrm{x}}$$"
    @test latex(z') == raw"$$\langle{0}\rvert_{\mathrm{z}}$$"
    @test latex(z' * z) == raw"$$\langle{0}\mid{0}\rangle_{\mathrm{z}}$$"
    @test latex(z' * x) == raw"$$\langle{0}\rvert_{\mathrm{z}}\,\lvert{0}\rangle_{\mathrm{x}}$$"
    @test latex(z' * general) == raw"$$\langle{0}\rvert_{\mathrm{z}}\,\lvert{0}\rangle$$"
    @test latex(z + x) == raw"$$\left(\lvert{0}\rangle_{\mathrm{z}} + \lvert{0}\rangle_{\mathrm{x}}\right)$$"
    @test plain(z) == "|0⟩[z]"
    @test plain(z') == "⟨0|[z]"
    @test plain(z' * x) == "(⟨0|[z] * |0⟩[x])"
    q1, q2 = DisplayBases(:q1), DisplayBases(:q2)
    @test plain(q1.z(0) * q2.x(0)) == "|0⟩[z,q1] * |0⟩[x,q2]"
    @test latex(q1.z(0) * q2.x(0)) ==
          raw"$$\lvert{0}\rangle_{\mathrm{z},\mathrm{q1}}\,\lvert{0}\rangle_{\mathrm{x},\mathrm{q2}}$$"
end
