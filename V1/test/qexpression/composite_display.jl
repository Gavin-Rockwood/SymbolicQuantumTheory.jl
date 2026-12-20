using Latexify: latexify

@testset "composite display context" begin
    tex(x) = String(latexify(x; env=:raw))
    H, K, L = HilbertSpace(:H), HilbertSpace(:K), HilbertSpace(:L)
    A, B, C = operator(:A,H), operator(:B,K), operator(:C,H)
    I_H, I_K, I_L = identityoperator(H), identityoperator(K), identityoperator(L)
    embedded = A*I_K
    @test repr(A) == "Â"
    @test tex(A) == raw"\hat{A}"
    @test repr(embedded) == "Â^(H)"
    @test tex(embedded) == raw"{\hat{A}}^{(H)}"
    @test repr(I_K*A) == "Â^(H)"
    @test repr(A*B) == "Â^(H) * B̂^(K)"
    @test tex(A*B) == raw"{\hat{A}}^{(H)} \, {\hat{B}}^{(K)}"
    @test repr(I_H*I_K) == "𝕀"
    @test repr((I_H*I_K)*I_L) == "𝕀"
    @test repr(A*(I_K*I_L)) == "Â^(H)"
    @test repr((A*C)*I_K) == "Â^(H) * Ĉ^(H)"
    @test repr((A+C)*I_K) in ("Â^(H) + Ĉ^(H)", "Ĉ^(H) + Â^(H)")
    @test repr((2A)*I_K) == "2 Â^(H)"
    @test repr(exp(I_H)*I_K) == "exp(𝕀)"
    @test repr(operator(:I,H)*I_K) == "Î^(H)"
    @test repr((A*B)*(C*I_K)) != repr(A*(B*(C*I_K)))

    explicit = QuantumDisplay(embedded; explicit=true)
    @test repr(explicit) == "Â ⊗ 𝕀"
    @test tex(explicit) == raw"\hat{A} \otimes \mathbb{I}"
    @test repr(QuantumDisplay(I_H*I_K;explicit=true)) == "𝕀 ⊗ 𝕀"
    @test occursin(raw"\otimes", repr(MIME"text/latex"(), explicit))
    @test repr(embedded) == "Â^(H)" # per-view preferences do not leak

    view = QuantumDisplay(A; space=TensorSpace((H,K)))
    @test view.value === A
    @test signature(view.value) == Signature(H,H)
    @test repr(view) == "Â^(H)"
    @test tex(view) == raw"{\hat{A}}^{(H)}"
    @test repr(QuantumDisplay(A;space=H)) == "Â"
    @test_throws ArgumentError QuantumDisplay(A;space=K)
    @test_throws ArgumentError QuantumDisplay(tr(B)*A;space=H)

    # Spaces retained inside scalar payloads contribute even when absent from
    # the enclosing operator's input/output signature.
    scalar_coefficient = tr(B)*A
    @test signature(scalar_coefficient) == Signature(H,H)
    @test occursin("Â^(H)", repr(scalar_coefficient))
    @test occursin("B̂^(K)", repr(scalar_coefficient))
    @test occursin(raw"{\hat{A}}^{(H)}", tex(scalar_coefficient))
    @test occursin(raw"{\hat{B}}^{(K)}", tex(scalar_coefficient))
    scalar_view = QuantumDisplay(tr(A)+tr(B))
    @test occursin("Â^(H)", repr(scalar_view)) && occursin("B̂^(K)", repr(scalar_view))
    @test occursin(raw"{\hat{A}}^{(H)}", tex(scalar_view)) && occursin(raw"{\hat{B}}^{(K)}", tex(scalar_view))
    @test occursin(raw"\otimes",tex(QuantumDisplay(tr(embedded);explicit=true)))

    psi = ket(:ψ,H)
    @test occursin("^(H)", repr((psi*psi')*I_K))
    @test repr(psi*ket(:χ,K)) == "|ψ⟩ ⊗ |χ⟩"
    @test occursin("Â^(H)",repr(embedded*(psi*ket(:χ,K))))
    @test occursin("Â^(H)",repr(partialtrace(embedded,[H])))
    @test repr(operator(:T;inputs=H,outputs=K)) == "T̂^(H → K)"
    @test occursin(raw"\to",tex(operator(:T;inputs=H,outputs=K)))
    @test occursin(raw"\right)^{2}", tex(embedded^2))
    @test occursin(raw"\right)^{\dagger}", tex(embedded'))

    spin = HilbertSpace(:spin; algebra=pauli_algebra())
    osc = ContinuousSpace(:oscillator)
    @test repr(operators(spin).sx*identityoperator(osc)) == "σ̂x^(spin)"
    @test occursin(raw"\mathrm{spin}", tex(operators(spin).sx*identityoperator(osc)))
    scalar_before = (hash(scalar_coefficient), scope(scalar_coefficient), tex(scalar_coefficient))
    tex(QuantumDisplay(scalar_coefficient;explicit=true))
    @test scalar_before == (hash(scalar_coefficient), scope(scalar_coefficient), tex(scalar_coefficient))
    before = (hash(embedded),signature(embedded),embedded.args)
    repr(embedded);tex(embedded);repr(explicit);tex(explicit)
    @test before == (hash(embedded),signature(embedded),embedded.args)
    @test embedded != A
    @test embedded*(psi*ket(:χ,K)) isa QExpr
end

@testset "space labels and superscripts" begin
    tex(x)=String(latexify(x;env=:raw))
    H,K=ContinuousSpace(:mode1),ContinuousSpace(:mode2)
    a,b=operators(H),operators(K)
    scoped_creation=tex(a.adag*b.a)
    @test occursin(raw"\left(\hat{a}^{\dagger}\right)^{(\mathrm{mode1})}",scoped_creation)
    occ=occupation_function((a.n,b.n),(x,y)->x^2+y)
    @test occursin(raw"\left({\hat{n}}^{(\mathrm{mode1})}\right)^{2}",tex(occ))
    @test occursin(raw"{\hat{n}}^{(\mathrm{mode2})}",tex(occ))
    @test !occursin(raw"{(\mathrm{mode1})}^{2}",tex(occ))
    @test occursin(raw"\hat{n}^{2}",tex(occupation_function(a.n,x->x^2)))
end
