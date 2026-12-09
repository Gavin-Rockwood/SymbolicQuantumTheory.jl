using Latexify: latexify

@testset "mathematical display" begin
    H = HilbertSpace(:H)
    K = HilbertSpace(:K)
    A, B, C = operator(:A,H), operator(:B,H), operator(:C,H)
    psi, phi = ket(:ψ,H), ket(:φ,H)
    tex(x) = String(latexify(x; env=:raw))
    @test repr(psi) == "|ψ⟩"
    @test repr(psi') == "⟨ψ|"
    @test repr(A*psi) == "A * |ψ⟩"
    @test repr((A*B)*C) == "(A * B) * C"
    @test repr(A*(B*C)) == "A * (B * C)"
    @test tex((A*B)*C) != tex(A*(B*C))
    @test occursin(raw"\left(", tex((A*B)*C))
    @test repr((A+B)*C) == "(A + B) * C" || repr((A+B)*C) == "(B + A) * C"
    @test occursin(raw"\left(", tex((A+B)*C))
    @test occursin(raw"\dagger", tex(A'))
    @test occursin(raw"\psi", tex(psi))
    @test occursin(raw"\rangle", tex(psi))
    @test occursin(raw"\langle", tex(psi'))
    @test repr(MIME"text/plain"(), A*psi) == repr(A*psi)
    @test repr(MIME"text/latex"(), A*psi) == "\$\$ " * tex(A*psi) * " \$\$"
    @test startswith(String(latexify(A)), raw"\begin{equation}")
    @test startswith(String(latexify(A; env=:inline)), "\$")
    @test showable(MIME"text/latex"(), A)
    @test occursin("⊗", repr(psi*ket(:χ,K)))
    @test occursin(raw"\otimes", tex(psi*ket(:χ,K)))
    @test occursin(raw"\operatorname{tr}", tex(tr(A)))
    @test !occursin("qtrace", tex(tr(A)))
    @test !occursin("qtrace", repr(tr(A)))
    @test !occursin("qoverlap", tex(overlap(psi,phi)))
    @test occursin(raw"\langle", tex(overlap(psi,phi)))
    @test occursin("⟨", repr(overlap(psi,phi)))
    @test occursin(raw"\operatorname{tr}_{", tex(partialtrace(operator(:T;inputs=(H,K),outputs=(H,K)),[H])))
    @test occursin(raw"\exp", tex(exp(A)))
    @test occursin("^{-2}", tex(operator(:V,H;invertible=true)^(-2)))
    @test tex(zerooperator(H)) == "0"
    @test tex(IDENTITY) == raw"\mathbb{I}"
    @test repr(IDENTITY) == "𝕀"
    @test tex(identityoperator(H)) == raw"\mathbb{I}"
    @test repr(identityoperator(H)) == "𝕀"
    @test repr(MIME"text/plain"(), identityoperator(H)) == "𝕀"
    @test repr(MIME"text/latex"(), identityoperator(H)) == "\$\$ " * tex(identityoperator(H)) * " \$\$"
    tensor_identity = identityoperator((H,K))
    @test repr(tensor_identity) == "𝕀"
    @test tex(tensor_identity) == raw"\mathbb{I}"
    @test tex(identityoperator(TensorSpace((H,K)))) == tex(tensor_identity)
    @test repr(identityoperator(FockSpace(H))) == "𝕀"
    @test tex(identityoperator(FockSpace(H))) == raw"\mathbb{I}"
    @test repr(A*identityoperator(K)) == "A^(H)"
    @test tex(A*identityoperator(K)) == raw"{A}^{(H)}"
    @test occursin(raw"\mathbb{I}", tex(A+1))
    @test repr(operator(:I,H)) == "I"
    @test tex(operator(:I,H)) == "I"
    @test identityoperator(H)*psi == psi
    @test repr(identityoperator(ContinuousSpace(:oscillator))) == "𝕀"
    @test repr(identityoperator(TensorSpace((H,)))) == "𝕀"
    o = operators(ContinuousSpace(:oscillator))
    @test repr(o.p*o.p) == "p^2"
    @test tex(o.p*o.p) == tex(o.p^2)
    @test repr((o.p*o.p)*o.p) == "p^3"
    @test tex(o.p*(o.p*o.p)) == tex(o.p^3)
    @test tex(o.p^2*o.p^3) == tex(o.p^5)
    @test repr(o.x*o.p) == "x * p"
    @test repr(o.p*o.x) == "p * x"
    @test tex(o.adag*o.adag) == tex(o.adag^2)
    @test tex(QuantumDisplay(o.p*o.p; space=(o.p.sig.left..., H))) ==
        tex(QuantumDisplay(o.p^2; space=(o.p.sig.left..., H)))
    @variables ω
    expanded_hosc = to_quadrature(ω*(o.n + 1//2); expand=true)
    @test occursin("p^2", repr(expanded_hosc))
    @test occursin("x^{2}", tex(expanded_hosc))
    @test occursin("p^{2}", tex(expanded_hosc))
    @test simplify(to_ladder((ω/2)*(o.x^2+o.p^2)-ω*(o.n+1//2); expand=true)) == zerooperator(o.p.sig.left)
    expanded_square = o.p*o.p
    repr(expanded_square); tex(expanded_square)
    @test expanded_square.op === :power
    @test repr(o.adag) == "a†"
    @test occursin(raw"\dagger", tex(o.adag))
    @test occursin(raw"\sigma", tex(operators(HilbertSpace(:spin;algebra=pauli_algebra())).sx))
    @variables α β
    @test occursin(raw"\alpha", tex((α+β)*A))
    @test occursin(raw"\frac", tex((1//2)*A))
    @test occursin(raw"\sqrt", tex(to_ladder(o.x)))
    angular = HilbertSpace(:angular; algebra=angular_momentum_algebra())
    @test repr(hbar) == "ℏ"
    @test tex(hbar) == raw"\hbar"
    @test occursin("ℏ", repr(hbar^2*A))
    @test occursin(raw"\hbar", tex(hbar^2*A))
    @test Symbolics.getname(Symbolics.unwrap(hbar)) === :hbar
    @test isequal(substitute(hbar^2, Dict(hbar=>2)), 4)
    @test occursin("a", tex(modeoperators(angular, 1).a))
    family = EigenFamily(H,:basis)
    @test occursin("ground", tex(ket(family, "ground state")))
    @test tex(ket(family,1;degeneracy=2)) != tex(ket(family,1;degeneracy=3))
    i = Index(:i,CountingMeasure(1:3))
    F = FockSpace(H)
    sumexpr = bound_sum(i,indexvalue(i)*modeoperators(F,i).n)
    @test occursin(raw"\sum",tex(sumexpr))
    @test !occursin(string(i.id),tex(sumexpr))
    @test !occursin(replace(string(i.id),"-"=>""),tex(sumexpr))
    @test occursin(raw"\sum",tex(bound_sum(i,indexvalue(i)^2)))
    x = Index(:x,ContinuousMeasure(:dx))
    @test occursin(raw"\int",tex(bound_integral(x,modeoperators(F,x).n)))
    @test occursin(raw"\delta",tex(delta(α,β)))
    @test occursin(raw"\delta",tex(delta(x,x)))
    @test !occursin(replace(string(x.id),"-"=>""),tex(delta(x,x)))
    @test repr(indexvalue(i)) == "i"
    @test tex(indexvalue(i)) == "i"
    @test !isequal(indexvalue(i), indexvalue(Index(:i,CountingMeasure(1:3))))
    @test !occursin("qdelta",tex(delta(x,x)))
    @test occursin(raw"\begin{equation}",String(latexify([A,B])))
    @test showable(MIME"text/latex"(), [A B])
    @test occursin("A", repr(MIME"text/latex"(), [A B]))
    before = (hash(sumexpr), signature(sumexpr), sumexpr.args)
    repr(sumexpr); tex(sumexpr)
    @test before == (hash(sumexpr), signature(sumexpr), sumexpr.args)
    @test simplify(o.a*o.adag-o.adag*o.a) == identityoperator(o.a.sig.left)
end
