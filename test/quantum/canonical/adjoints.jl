using Symbolics: @variables

@testset "Automatic canonical adjoints" begin
    H = HilbertSpace(:automatic_adjoint; dimension=2)
    ψ, ϕ = ket(:ψ, H), ket(:ϕ, H)
    A, B = operator(:A, H), operator(:B, H)
    @variables a b

    superposition = (1 + 2im) * ψ - (a + im*b) * ϕ
    expected = (1 - 2im) * ψ' - (a - im*b) * ϕ'
    @test simplify(superposition') == simplify(expected)
    @test superposition' == adjoint(superposition; auto=true)
    @test superposition'.method === (+)
    @test (superposition')' == superposition
    @test (QExpr(a + im*b))' == QExpr(a - im*b)

    held = adjoint(superposition; auto=false)
    @test held.method === adjoint
    @test only(held.arguments) === superposition
    @test simplify(held) == simplify(expected)

    @test (A * B)'.arguments == (B', A')
    @test (A * B)' != A' * B'
    @test ((A * B)')' == A * B
    middle_scalar = A * (a + im*b) * B
    @test middle_scalar'.arguments == (B', QExpr(a - im*b), A')
    @test (middle_scalar')' == middle_scalar
    @test (A * (ψ + ϕ))'.arguments == ((ψ + ϕ)', A')
    @test first((A * (ψ + ϕ))'.arguments).method === (+)
    factored = (1 + im) * (ψ + ϕ)
    @test factored'.arguments == (QExpr(1 - im), ψ' + ϕ')
    @test adjoint(A * B; auto=false).method === adjoint
    @test (adjoint(A * B; auto=false) * A)' == A' * A * B
    @test (adjoint(A + B; auto=false) + A)' == A + B + A'

    K = HilbertSpace(:automatic_adjoint_other; dimension=2)
    χ = ket(:χ, K)
    @test (ψ * χ)'.arguments == (χ', ψ')
    @test quantum_role((ψ * χ)') === :bra
    @test ((ψ * χ)')' == ψ * χ

    infinite = HilbertSpace(:automatic_adjoint_domain)
    core = dense_domain(infinite, VectorSpace(:automatic_adjoint_core, ComplexField()))
    R = operator(Map(:restricted, Hom(core, infinite)))
    restricted = R * ket(:input, infinite)
    @test restricted'.method === adjoint
    @test only(restricted'.arguments) === restricted
    @test restricted' == adjoint(restricted; auto=false)
end

@testset "Declared adjoints and transmon display" begin
    @algebra AdjointTransmon begin
        @hermitian N
        @unitary S
        @operator a create
        @adjoints begin
            a => create
        end
        @derived jump = (S + S') / 2
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    q1, q2 = AdjointTransmon(:q1), AdjointTransmon(:q2)
    @test q1.a' == adjoint(q1.a; auto=false) == q1.create
    @test q1.create' == q1.a
    @test q1.N' == adjoint(q1.N; auto=false) == q1.N
    @test (q1.a * q2.create)' == q2.a * q1.create

    ψ = simplify(q1.jump * q1.charge(1))
    bra_display = repr(MIME"text/latex"(), ψ')
    @test startswith(bra_display, raw"$$") && endswith(bra_display, raw"$$")
    @test occursin(raw"\langle{2}\rvert_{\mathrm{q1}}", bra_display)
    @test occursin(raw"\langle{0}\rvert_{\mathrm{q1}}", bra_display)
    @test !occursin(raw"^{\dagger}", bra_display)
    @test occursin(raw"^{\dagger}", repr(MIME"text/latex"(), adjoint(ψ; auto=false)))
    @test simplify(ψ' * q1.charge(2)) == 1 // 2

    @testset "Phased Bell projectors without basis enumeration" begin
        phase = (1 + im) * (1 // 2)
        zero_pair = q1.charge(0) * q2.charge(0)
        one_pair = q1.charge(1) * q2.charge(1)
        @test q1.space != q2.space
        for bell in (phase * (zero_pair + one_pair), phase * zero_pair + phase * one_pair)
            @test quantum_role(bell) === :ket
            @test simplify(bell' * bell) == 1
            for bra in (bell', adjoint(bell; auto=false))
                ρ = bell * bra
                @test density(ρ; max_terms=0) === ρ
                @test simplify(tr(ρ); max_terms=0) == 1
            end
        end
    end
end
