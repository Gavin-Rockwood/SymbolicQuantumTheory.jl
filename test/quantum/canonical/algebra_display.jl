@testset "Canonical quantum algebra summaries" begin
    @algebra DisplayTransmon HilbertSpace(:display_transmon; dimension=2) begin
        @unitary @hermitian X
        @unitary S
        @hermitian N
        @operator J₊ J₋
        @operator D(α) :unitary
        @adjoints J₊ => J₋
        @derived jump = (J₊ + J₋) / 2
        @products begin
            X * X => 1
        end
        @commutators begin
            [N, J₊] => J₊
        end
        @basis charge(n ∈ 0:1) begin
            @eigen N => n
            @action X => charge(1 - n)
        end
        @trace N = 1
    end
    q1 = DisplayTransmon(Symbol("q_1%"))
    q2 = DisplayTransmon(:q2)
    compact = repr(q1)
    plain = repr(MIME"text/plain"(), q1)
    latex = repr(MIME"text/latex"(), q1)

    @test occursin("q_1%", compact) && !occursin('\n', compact)
    @test repr(MIME"text/plain"(), q1; context=:compact => true) == compact
    @test occursin("q2", repr(q2)) && !occursin("q2", compact)
    for member in ("X", "N", "J₊", "J₋", "jump", "charge")
        @test occursin(member, plain)
    end
    for category in ("unitary", "hermitian", "trace", "commutator")
        @test occursin(category, lowercase(plain))
    end
    @test occursin(r"\b(?:basis|bases)\b", lowercase(plain))
    @test occursin(r"\bS\b[^;\n]*Unitary", plain)
    @test startswith(latex, raw"$$") && endswith(latex, raw"$$")
    @test occursin(raw"q\_1\%", latex)
    @test occursin("charge", latex) && occursin("jump", latex)
    @test occursin(raw"\hat{\mathrm{X}}", latex)
    @test occursin(raw"\hat{\mathrm{J}}_{+}", latex)
    @test occursin(raw"\hat{\mathrm{D}}", latex)
    @test !occursin(raw"\hat{\mathrm{charge}}", latex)

    H = HilbertSpace(:direct_display; dimension=2)
    Z = operator(:Z, H)
    manual = QAlgebra(H; products=(Z * Z => 1,), operators=(; Z))
    @test occursin("Z", repr(MIME"text/plain"(), manual))
    direct_latex = repr(MIME"text/latex"(), manual)
    @test startswith(direct_latex, raw"$$") && endswith(direct_latex, raw"$$")
    @test occursin(raw"\hat{\mathrm{Z}}", direct_latex)
    @test occursin("direct_display", repr(manual))

    empty = QAlgebra(H)
    @test occursin("direct_display", repr(MIME"text/plain"(), empty))
    empty_math = repr(MIME"text/latex"(), empty)
    @test startswith(empty_math, raw"$$") && endswith(empty_math, raw"$$")
end

@testset "Operator order display" begin
    @algebra DisplayOrder begin
        @operator a
        @order a' a
    end
    @test occursin(r"Order.*a† ≺ a", repr(MIME"text/plain"(), DisplayOrder))
    latex = repr(MIME"text/latex"(), DisplayOrder)
    @test occursin("Order", latex)
    @test occursin(raw"\prec", latex)
end
