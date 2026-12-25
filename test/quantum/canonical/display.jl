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
    @test latex(operator(:J₊, H)) == raw"$$\hat{\mathrm{J}}_{+}$$"
    @test latex(operator(:Q₂³, H)) == raw"$$\hat{\mathrm{Q}}_{2}^{3}$$"
    @test latex(operator(Symbol("a_1%"), H)) == raw"$$\hat{\mathrm{a\_1\%}}$$"
    @variables ℏ
    symbolic = latex(ℏ^2 * up)
    @test occursin('^', symbolic)
    @test occursin(raw"\lvert\mathrm{up}\rangle", symbolic)
    @test !occursin(raw"\texttt", symbolic)
    @test latex(2 * up) == raw"$$2\,\lvert\mathrm{up}\rangle$$"
    @test latex(up + other') ==
          raw"$$\left(\lvert\mathrm{up}\rangle + \lvert\mathrm{other}\rangle\right)$$"
    @test occursin(raw"^{\dagger}", latex(adjoint(up * up'; auto=false)))
    @test occursin(raw"\mathrm{up\_1\%}", latex(ket(Symbol("up_1%"), H)))
    @test occursin(raw"\texttt{unsafe\{\$", latex(QExpr(Symbol("unsafe{\$"))))
    @test sprint(show, up) == "up"
end

@testset "Consecutive operator powers in display" begin
    @algebra DisplayPower begin
        @operator a b
        @basis state(n ∈ 0:1) begin end
    end
    a, b = DisplayPower.a, DisplayPower.b
    plain(expr) = repr(MIME"text/plain"(), expr)
    latex(expr) = repr(MIME"text/latex"(), expr)
    cube = a*a*a
    @test plain(cube) == "a^3"
    @test latex(cube) == raw"$${\hat{\mathrm{a}}}^{3}$$"
    @test length(cube.arguments) == 3
    @test plain(a'*a') == "(a†)^2"
    @test latex(a'*a') == raw"$$\left({\hat{\mathrm{a}}}^{\dagger}\right)^{2}$$"
    @test plain(a*b*a) == "(a * b * a)"
    @test !occursin(raw"^{2}", latex(a*b*a))
    @test !occursin("^2", plain(a*2*a))
    @test !occursin(raw"^{2}", latex(a*2*a))
    @test plain((a+b)*(a+b)) == "(a + b)^2"
    @test plain(cos(a)*cos(a)) == "(cos(a))^2"
    @test occursin(raw"\left(\cos\left(", latex(cos(a)*cos(a)))
    @test plain((-a)*(-a)) == "(-a)^2"
    @test occursin(raw"\left(-\hat{\mathrm{a}}\right)^{2}", latex((-a)*(-a)))

    q1, q2 = DisplayPower(:b1), DisplayPower(:b2)
    @test plain(q1.a*q1.a*q2.a*q1.a) == "a[b1]^2 * a[b2] * a[b1]"
    @test occursin(raw"{\hat{\mathrm{a}}}_{\mathrm{b1}}}^{2}", latex(q1.a*q1.a*q2.a))
    @test plain(q1.a'*q1.a') == "(a[b1]†)^2"
    @test !occursin("^2", plain(q1.state(0)*q2.state(0)))
    @test !occursin(raw"^{2}", latex(q1.state(0)*q2.state(0)))
    @test !occursin(raw"^{2}", latex(q1.state(0)'*q2.state(0)'))

    scripted = operator(:Q₂³, q1.space)
    @test occursin(raw"_{2}^{3}}^{2}", latex(scripted*scripted))

    @variables n m
    @test plain((n + m)*a*a) == "(" * sprint(show, n + m) * ") * a^2"
    @test plain(-((n + m)*a*a)) == "-((" * sprint(show, n + m) * ") * a^2)"
    @test plain(q1.a^n) == "a[b1]^n"
    @test occursin(raw"{\hat{\mathrm{a}}}_{\mathrm{b1}}}^{n}", latex(q1.a^n))
    @test plain((a + b)^(n + 1)) == "(a + b)^(" * sprint(show, n + 1) * ")"
    @test occursin(raw"\right)}^{", latex((a + b)^(n + 1)))
    @test plain((a')^n) == "(a†)^n"
    @test occursin(raw"^{\dagger}\right)^{n}", latex((a')^n))
    @test plain((a^n)^m) == "(a^n)^m"
    @test plain((a^n)*(a^n)) == "(a^n)^2"
    @test plain((a^n)*(a^m)) == "a^n * a^m"
    @test occursin(raw"^{n}\right)^{2}", latex((a^n)*(a^n)))
    @test plain((a*b)^(-n)) == "(a * b)^(-n)"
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
    @test latex(operator(identitymap(H))) == raw"$$\hat{\mathrm{I}}$$"

    common = 2 * ψ - 2 * ϕ
    written = common.arguments
    original_hash = hash(common)
    @test latex(common) ==
          raw"$$2\,\left(\lvert\mathrm{ψ}\rangle - \lvert\mathrm{ϕ}\rangle\right)$$"
    @test common.arguments === written && hash(common) == original_hash
    @test repr(common) == "((2 * ψ) + -(2 * ϕ))"
    @test latex((-2) * ψ + (-2) * ϕ) ==
          raw"$$2\,\left(-\lvert\mathrm{ψ}\rangle - \lvert\mathrm{ϕ}\rangle\right)$$"
    @test latex(2 * ψ + 3 * ϕ) ==
          raw"$$\left(2\,\lvert\mathrm{ψ}\rangle + 3\,\lvert\mathrm{ϕ}\rangle\right)$$"
    @variables t
    negative_weight = (-1 // 2) * t
    @test latex(ψ + negative_weight * ϕ) == latex(ψ - ((1 // 2) * t) * ϕ)
    @test !occursin(r"\+\s*-", latex(ψ + negative_weight * ϕ))
    @test occursin(raw"\,\lvert\mathrm{ϕ}\rangle", latex(ψ + negative_weight * ϕ))
    @variables x z d
    denominator = d * (x + z)^(1//4)
    @test latex(ψ + ((-2x * z) / denominator) * ϕ) ==
          latex(ψ - ((2x * z) / denominator) * ϕ)
    for numerator in (-2x * z, -2x * z - 2d * t)
        rendered = latex(ψ + (numerator / denominator) * ϕ)
        @test occursin(raw" - \frac{2", rendered)
        @test occursin(raw"\frac{1}{4}", rendered)
    end
    rendered_sum = latex(ψ + ((-2x * z - 2d * t) / denominator) * ϕ)
    @test occursin(r"\\frac\{2[^{}]+ \+ 2[^{}]+\}", rendered_sum)
    mixed_weight = (2x * z - 2d * t) / d^2
    @test occursin(raw" + \frac{", latex(ψ + mixed_weight * ϕ))
    @test latex(t * ψ + t * ϕ) ==
          raw"$$t\,\left(\lvert\mathrm{ψ}\rangle + \lvert\mathrm{ϕ}\rangle\right)$$"
    @test latex((1 + im) * ψ + (1 + im) * ϕ) ==
          raw"$$\left(1 + \mathrm{i}\right)\,\left(\lvert\mathrm{ψ}\rangle + \lvert\mathrm{ϕ}\rangle\right)$$"
end

@testset "Labelled joint display keeps the scalar in front" begin
    @algebra DisplayQubit begin
        @operator Z
        @unitary U
        @basis state(n ∈ 0:1) begin end
        @family sample(n ∈ 0:1) begin end
    end
    q1, q2 = DisplayQubit(:q1), DisplayQubit(:q2)
    a = q1.state(0) * q2.state(0)
    b = q1.state(1) * q2.state(1)
    amplitude = 1 // 2 + (1 // 2) * im
    P = q1.state(0) * q1.state(0)'
    projected = simplify(P * (amplitude * (a + b)))
    latex(expr) = repr(MIME"text/latex"(), expr)
    plain(expr) = repr(MIME"text/plain"(), expr)
    coefficient = raw"\left(\frac{1}{2} + \frac{\mathrm{i}}{2}\right)"
    @test latex(projected) == raw"$$" * coefficient *
          raw"\,\lvert{0}\rangle_{\mathrm{q1}}\,\lvert{0}\rangle_{\mathrm{q2}}$$"
    @test latex(q1.state(0)) == raw"$$\lvert{0}\rangle_{\mathrm{q1}}$$"
    @test latex(q1.state(0)') == raw"$$\langle{0}\rvert_{\mathrm{q1}}$$"
    @test latex(q1.state(0)' * q1.state(1)) == raw"$$\langle{0}\mid{1}\rangle_{\mathrm{q1}}$$"
    @test latex(q1.state(0)' * q2.state(1)) ==
          raw"$$\langle{0}\rvert_{\mathrm{q1}}\,\lvert{1}\rangle_{\mathrm{q2}}$$"
    @test latex(q1.Z) == raw"$$" * raw"{\hat{\mathrm{Z}}}_{\mathrm{q1}}$$"
    @test latex(operator(:Z, q1.space)) == raw"$$\hat{\mathrm{Z}}$$"
    @test latex(simplify(q1.U' * q1.U)) == raw"$$\hat{\mathrm{I}}_{\mathrm{q1}}$$"
    @test plain(q1.state(0)) == "|0⟩[state,q1]"
    @test plain(q1.Z) == "Z[q1]"

    default = DisplayQubit.state(0)
    bare = ket((0,), DisplayQubit.space)
    @test latex(default) == raw"$$\lvert{0}\rangle$$"
    @test latex(default' * default) == raw"$$\langle{0}\mid{0}\rangle$$"
    @test latex(default' * bare) ==
          raw"$$\langle{0}\rvert^{(\mathrm{state})}\,\lvert{0}\rangle$$"
    @test latex(DisplayQubit.sample(0)) == raw"$$\lvert{0}\rangle^{(\mathrm{sample})}$$"
    @test plain(default) == "|0⟩[state]"
    scaled_map = generate_map(amplitude * operator(:A, q1.space))
    @test occursin(coefficient * raw"\,\hat{\mathrm{A}}", latex(scaled_map))
    @test occursin(coefficient, tikz(diagram(scaled_map; backend=:tikz)))
    @test latex(operator(:J₊, q1.space) * operator(:J₋, q2.space)) ==
          raw"$${\hat{\mathrm{J}}_{+}}_{\mathrm{q1}}\,{\hat{\mathrm{J}}_{-}}_{\mathrm{q2}}$$"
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
    @test latex(z) == raw"$$\lvert{0}\rangle^{(\mathrm{z})}$$"
    @test latex(x) == raw"$$\lvert{0}\rangle^{(\mathrm{x})}$$"
    @test latex(z') == raw"$$\langle{0}\rvert^{(\mathrm{z})}$$"
    @test latex(z' * z) == raw"$$\langle{0}\mid{0}\rangle^{(\mathrm{z})}$$"
    @test latex(z' * x) == raw"$$\langle{0}\rvert^{(\mathrm{z})}\,\lvert{0}\rangle^{(\mathrm{x})}$$"
    @test latex(z' * general) == raw"$$\langle{0}\rvert^{(\mathrm{z})}\,\lvert{0}\rangle$$"
    @test latex(z + x) == raw"$$\left(\lvert{0}\rangle^{(\mathrm{z})} + \lvert{0}\rangle^{(\mathrm{x})}\right)$$"
    @test plain(z) == "|0⟩[z]"
    @test plain(z') == "⟨0|[z]"
    @test plain(z' * x) == "(⟨0|[z] * |0⟩[x])"
    q1, q2 = DisplayBases(:q1), DisplayBases(:q2)
    @test plain(q1.z(0) * q2.x(0)) == "|0⟩[z,q1] * |0⟩[x,q2]"
    @test latex(q1.z(0) * q2.x(0)) ==
          raw"$$\lvert{0}\rangle_{\mathrm{q1}}^{(\mathrm{z})}\,\lvert{0}\rangle_{\mathrm{q2}}^{(\mathrm{x})}$$"
    @test latex(q1.z(0) * q1.x(1)') ==
          raw"$$\lvert{0}\rangle_{\mathrm{q1}}^{(\mathrm{z})}\,\langle{1}\rvert_{\mathrm{q1}}^{(\mathrm{x})}$$"
    @test latex(q1.z(0)' * q1.z(1)) == raw"$$\langle{0}\mid{1}\rangle_{\mathrm{q1}}^{(\mathrm{z})}$$"
end

@testset "Hats label operators only" begin
    @algebra HattedOperators begin
        @operator A
        @operator D(α)
    end
    q = HattedOperators(:hat_site)
    latex(expr) = repr(MIME"text/latex"(), expr)
    @variables α

    dressed = latex(q.A')
    @test occursin(raw"\hat{\mathrm{A}}", dressed)
    @test occursin(raw"^{\dagger}", dressed)
    @test occursin(raw"_{\mathrm{hat\_site}}", dressed)
    @test occursin(raw"\hat{\mathrm{D}}\left(", latex(q.D(α)))
    @test occursin(raw"\hat{\mathrm{D}}\left(", latex(q.D(α)'))
    @test count(raw"\hat{", latex(q.D(α)')) == 1

    @test repr(MIME"text/plain"(), q.A) == "A[hat_site]"
    @test occursin("D(", repr(MIME"text/plain"(), q.D(1)))
    @test !occursin("̂", repr(MIME"text/plain"(), q.D(1)))
    @test !occursin(raw"\hat{", latex(α * ket(:ψ, q.space)))
    @test !occursin(raw"\hat{", latex(QExpr(im)))
    @test occursin(raw"\hat{\mathrm{id}}", latex(generate_map(operator(identitymap(q.space)))))

    V, W = VectorSpace(:generic_input, ComplexField()), VectorSpace(:generic_output, ComplexField())
    generic = Map(:A, Hom(V, W))
    @test occursin(raw"\mathrm{A}", latex(generic))
    @test !occursin(raw"\hat{", latex(generic))
end

@testset "Multiline quantum equations" begin
    space = HilbertSpace(:left)
    A, B, C, D = operator.((:A, :B, :C, :D), Ref(space))
    latex(x) = repr(MIME"text/latex"(), x)
    plain(x) = repr(MIME"text/plain"(), x)
    body(x) = chop(latex(x); head=2, tail=2)
    rows(x) = split(latex(x), "\\\\")

    short = A - B
    @test latex(equation(short)) == latex(short)
    @test !occursin(raw"\begin{aligned}", latex(short))
    long = sum(i * operator(Symbol("signal_", i), space) for i in 1:16)
    written, original_hash, text = long.arguments, hash(long), plain(long)
    @test startswith(latex(long), raw"$$\begin{aligned}")
    @test endswith(latex(long), raw"\end{aligned}$$")
    @test length(rows(long)) > 1
    @test length(rows(equation(long; max_width=1000))) == 1
    @test length(rows(equation(long; terms_per_line=8))) == 2
    @test long.arguments === written && hash(long) == original_hash
    @test plain(equation(long; terms_per_line=2)) == text
    @test plain(long) == text

    H = -A + 2 * B + (-1 // 2) * C + D
    rendered = rows(equation(H; terms_per_line=2, max_width=80, label=:H))
    @test length(rendered) == 2
    @test occursin(raw"\hat{\mathrm{H}} &=", first(rendered))
    @test occursin("-" * body(A) * " + " * body(2 * B), first(rendered))
    @test occursin(raw"&\quad {}- " * body(C / 2) * " + " * body(D), last(rendered))
    @test length(rows(equation(H; terms_per_line=2, max_width=1))) == 4
    @test occursin(raw"\mathrm{H\_1\%} = ", latex(equation(A; label="H_1%")))
    @test !occursin(raw"\hat", latex(equation(ket(:ψ, space); label=:ψ)))

    @variables x y
    scalar = QExpr(x - 2y + x^2)
    @test length(rows(equation(scalar; terms_per_line=1))) == 3
    @test !occursin(r"\+\s*-", latex(equation(scalar; terms_per_line=1)))
    fraction = ((x + y) / (x^2 + y^2)) * (A + B) * C'
    factored = 3 * (A - B + C - D)
    nested = rows(equation(fraction + cos(A + D) + factored; max_width=1))
    @test length(nested) == 3
    @test all(occursin(body(term), line)
              for (term, line) in zip((fraction, cos(A + D), factored), nested))
    common = rows(equation(3 * A - 3 * B + 3 * C; terms_per_line=1))
    @test length(common) == 3
    @test occursin(raw"3\,\bigl(", first(common))
    @test occursin(raw"&\quad {}+ " * body(C) * raw"\bigr)", last(common))
    joint = A + operator(:A, HilbertSpace(:right))
    labelled = latex(equation(joint; terms_per_line=1))
    @test all(occursin(label, labelled) for label in (raw"\mathrm{left}", raw"\mathrm{right}"))
    @test !occursin(raw"\begin{aligned}", latex([long short]))

    for invalid in (0, -1, false, 1.5)
        @test_throws ArgumentError equation(H; terms_per_line=invalid)
        @test_throws ArgumentError equation(H; max_width=invalid)
    end
    @test_throws ArgumentError equation(H; label="")
    @test_throws ArgumentError equation(H; label=1)
end

@testset "LaTeX display of canonical arrays" begin
    H = HilbertSpace(:display_array)
    raise = operator(:J₊, H)
    lower = operator(:J₋, H)
    ground = ket(:ground, H)
    column = [raise^2, lower, ground]
    row = reshape([ground', raise], 1, 2)
    rectangle = [raise^2 lower ground; lower^2 raise ground']
    submatrix = view(rectangle, :, 2:3)
    body(expr) = chop(repr(MIME"text/latex"(), expr); head=2, tail=2)

    for (array, expected) in ((column, [[raise^2], [lower], [ground]]),
                              (row, [[ground', raise]]),
                              (rectangle, [[raise^2, lower, ground], [lower^2, raise, ground']]),
                              (submatrix, [[lower, ground], [raise, ground']]))
        @test showable(MIME"text/latex"(), array)
        rendered = repr(MIME"text/latex"(), array)
        expected_rows = [join(body.(entries), " & ") for entries in expected]
        @test rendered == raw"$$\begin{bmatrix}" *
                         join(expected_rows, raw" \\ ") * raw"\end{bmatrix}$$"
    end

    for empty in (similar(column, 0), similar(rectangle, (0, 2)))
        @test showable(MIME"text/latex"(), empty)
        @test repr(MIME"text/latex"(), empty) == raw"$$\begin{bmatrix}\end{bmatrix}$$"
    end

    plain = repr(MIME"text/plain"(), column)
    @test occursin("3-element Vector", plain)
    @test occursin("J₊^2", plain)
    @test occursin(" ground", plain)
    @test !occursin(raw"\begin{bmatrix}", plain)
end

@testset "Symbolic products avoid tilde spacing in LaTeX" begin
    H = HilbertSpace(:products)
    @variables g ω t κ
    states = [ket(Symbol(:s, k), H) for k in 1:8]
    total = sum(k * g^2 * ω * t * κ / (2ω) * state for (k, state) in enumerate(states))
    rendered = repr(MIME"text/latex"(), total)
    # KaTeX counts each ~ as a macro expansion and refuses output with more than 1000.
    @test !occursin('~', rendered)
    @test occursin(raw"\ ", rendered)
end
