using Latexify: latexify

@testset "mathematical display" begin
    H = HilbertSpace(:H)
    K = HilbertSpace(:K)
    A, B, C = operator(:A,H), operator(:B,H), operator(:C,H)
    psi, phi = ket(:ψ,H), ket(:φ,H)
    tex(x) = String(latexify(x; env=:raw))
    @test repr(psi) == "|ψ⟩"
    @test repr(psi') == "⟨ψ|"
    @test repr(A*psi) == "Â * |ψ⟩"
    @test repr((A*B)*C) == "(Â * B̂) * Ĉ"
    @test repr(A*(B*C)) == "Â * (B̂ * Ĉ)"
    @test tex((A*B)*C) != tex(A*(B*C))
    @test occursin(raw"\left(", tex((A*B)*C))
    @test repr((A+B)*C) == "(Â + B̂) * Ĉ" || repr((A+B)*C) == "(B̂ + Â) * Ĉ"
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
    @test tex(exp(A)) == "e^{"*tex(A)*"}"
    @test startswith(tex(sin(A)),raw"\sin")
    @test startswith(tex(cos(A)),raw"\cos")
    @test occursin("^{-2}", tex(operator(:V,H;invertible=true)^(-2)))
    @test tex(zerooperator(H)) == "0"
    @test tex(IDENTITY) == "1"
    @test repr(IDENTITY) == "1"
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
    @test repr(A*identityoperator(K)) == "Â^(H)"
    @test tex(A*identityoperator(K)) == raw"{\hat{A}}^{(H)}"
    @test occursin(raw"\mathbb{I}", tex(A+1))
    @test repr(operator(:I,H)) == "Î"
    @test tex(operator(:I,H)) == raw"\hat{I}"
    @test identityoperator(H)*psi == psi
    @test repr(identityoperator(ContinuousSpace(:oscillator))) == "𝕀"
    @test repr(identityoperator(TensorSpace((H,)))) == "𝕀"
    o = operators(ContinuousSpace(:oscillator))
    @test repr(o.p*o.p) == "p̂^2"
    @test tex(o.p*o.p) == tex(o.p^2)
    @test repr((o.p*o.p)*o.p) == "p̂^3"
    @test tex(o.p*(o.p*o.p)) == tex(o.p^3)
    @test tex(o.p^2*o.p^3) == tex(o.p^5)
    @test repr(o.x*o.p) == "x̂ * p̂"
    @test repr(o.p*o.x) == "p̂ * x̂"
    @test tex(o.adag*o.adag) == tex(o.adag^2)
    @test tex(QuantumDisplay(o.p*o.p; space=(o.p.sig.left..., H))) ==
        tex(QuantumDisplay(o.p^2; space=(o.p.sig.left..., H)))
    @variables ω
    @test occursin("e^{",tex(QuantumDisplay(exp(ω))))
    expanded_hosc = to_quadrature(ω*(o.n + 1//2); expand=true)
    @test occursin("p̂^2", repr(expanded_hosc))
    @test occursin(raw"\hat{x}^{2}", tex(expanded_hosc))
    @test occursin(raw"\hat{p}^{2}", tex(expanded_hosc))
    @test simplify(to_ladder((ω/2)*(o.x^2+o.p^2)-ω*(o.n+1//2); expand=true)) == zerooperator(o.p.sig.left)
    expanded_square = o.p*o.p
    repr(expanded_square); tex(expanded_square)
    @test expanded_square.op === :power
    @test repr(o.adag) == "â†"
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
    @test !occursin("KroneckerDelta",tex(delta(x,x)))
    @test occursin(raw"\begin{equation}",String(latexify([A,B])))
    @test showable(MIME"text/latex"(), [A B])
    @test occursin("A", repr(MIME"text/latex"(), [A B]))
    before = (hash(sumexpr), signature(sumexpr), sumexpr.args)
    repr(sumexpr); tex(sumexpr)
    @test before == (hash(sumexpr), signature(sumexpr), sumexpr.args)
    @test simplify(o.a*o.adag-o.adag*o.a) == identityoperator(o.a.sig.left)
end

@testset "operator hats and scalar grouping" begin
    H=HilbertSpace(:display); A=operator(:A,H); B=operator(:B,H)
    tex(x)=String(latexify(x;env=:raw))
    @variables α β
    @test tex(2A)==raw"2\,\hat{A}"
    @test tex(-2A)==raw"-2\,\hat{A}"
    @test tex(A/2)==raw"\frac{1}{2}\,\hat{A}"
    @test tex(2im*A)==raw"2i\,\hat{A}"
    @test tex(-im*A)==raw"-i\,\hat{A}"
    @test repr((im//2)*A)=="1//2 * im Â"
    @test tex((im//2)*A)==raw"\frac{1}{2}i\,\hat{A}"
    @test repr(2A)=="2 Â"
    @test repr((1+2im)*A)=="(1 + 2im) Â"
    @test occursin(raw"\left(",tex((1+2im)*A))
    @test occursin(raw"\left(",tex((α+β)*A))
    @test !occursin(raw"\left(",tex(α*A))
    @test !occursin(raw"\left(",tex(α*β*A))
    @test occursin(raw"\left(",tex(2*(A+B)))
    @test !occursin(raw"\hat",tex(ket(:ψ,H)))
    ncharge=operator(:n_charge,H)
    @test tex(ncharge)==raw"\hat{n}_{\mathrm{charge}}"
    @test tex(ncharge')==raw"\hat{n}_{\mathrm{charge}}^{\dagger}"
    @test tex(ncharge^2)==raw"\hat{n}_{\mathrm{charge}}^{2}"
    @test tex(ncharge*identityoperator(HilbertSpace(:spectator)))==
        raw"{\hat{n}_{\mathrm{charge}}}^{(\mathrm{display})}"
    @test tex(operator(:AB_i,H))==raw"\widehat{AB}_{i}"
    @test tex(operator(:σₓ,H))==raw"\hat{\sigma}_{x}"
    @test tex(operator(:x₁,H))==raw"\hat{x}_{1}"
    @test tex(operator(:L²,H)^3)==raw"\left(\hat{L}^{2}\right)^{3}"
    @test tex(operator(Symbol("L²_charge"),H))==raw"\hat{L}^2_{\mathrm{charge}}"
    @test tex(operator(Symbol("σₓ_charge"),H))==raw"\left(\hat{\sigma}_x\right)_{\mathrm{charge}}"
    @test !occursin(raw"\widehat",tex(ket(:AB_i,H)))
    @test occursin(raw"n_{charge}",tex(ket(:n_charge,H)))
    o=operators(ContinuousSpace(:hat_oscillator))
    @test tex(o.adag)==raw"\hat{a}^{\dagger}"
    @test tex(operators(HilbertSpace(:spin;algebra=pauli_algebra())).sx)==raw"\hat{\sigma}_{x}"
    @test tex(operators(HilbertSpace(:angular;algebra=angular_momentum_algebra())).J2)==raw"\hat{J}^{2}"
    C=MapContext(:typed_display;linear=true,dagger=true)
    a,b=MapObject(C,:a),MapObject(C,:b)
    X=morphism(:X,a,a); f=morphism(:f,a,b)
    @test tex(2X)==raw"2\,\hat{X}"
    @test tex(X/2)==raw"\frac{1}{2}\,\hat{X}"
    @test tex(f)=="f"
    @test tex(X^2)==raw"\hat{X}^{2}"
    @test tex(X')==raw"\hat{X}^{\dagger}"
    named=morphism(:AB_i,domain(X),domain(X))
    @test tex(named)==raw"\widehat{AB}_{i}"
    Y=morphism(:Y,a,a)
    @test tex(X*Y)==raw"\hat{X} \, \hat{Y}"
    # Keep term order fixed in these display fixtures, independently of the
    # algebra's structural ordering for each fresh context.
    ordered_sum(x,y)=SymbolicQuantumTheory.raw(:add,(x,y),signature(x))
    @test tex(ordered_sum(Y,-X))==raw"\hat{Y} - \hat{X}"
    @test repr(ordered_sum(Y,-X))=="Ŷ - X̂"
    @test occursin(raw" - \frac{1}{2}",tex(ordered_sum(Y,-(α/2)*X)))
    @test occursin(raw" - \frac{1}{2}",tex(ordered_sum(A,-(α/2)*B)))
    @test tex((X*Y)*X)!=tex(X*(Y*X))
    @test occursin(raw"\left(",tex((α+β)*X))
    @test occursin(raw"\left(",tex(2*(X+identitymap(a))))
    before=(hash(A),signature(A),A.args)
    tex(2A);repr(2A)
    @test (hash(A),signature(A),A.args)==before
end

@testset "oscillator phase display" begin
    @variables ω t
    h=ContinuousSpace(:phase_display); o=operators(h)
    A=o.n; n₂=fock_state(h,2)
    tex(x)=String(latexify(x;env=:raw))
    for sign in (1,-1)
        coefficient=sign*im*t*ω
        @test occursin(raw"\omega\,i",tex(coefficient*A))
        @test !occursin(raw"\omegai",tex(coefficient*A))
        U=exp(coefficient*(A+1//2))
        @test occursin(raw"\omega\,i",tex(U))
        evolved=simplify(U*n₂)
        angle=(sign*5//2)*t*ω
        @test evolved==complex(cos(angle),sin(angle))*n₂
        @test startswith(tex(evolved),"e^{")
        @test occursin(raw"\omega\,i}",tex(evolved))
        @test !occursin("e^{0}",tex(evolved))
        @test startswith(repr(evolved),"exp(")
    end
    @test !startswith(tex(complex(cos(t),sin(ω))*n₂),"e^{")
    @test simplify(exp(im*t*A)*fock_state(h,0))==fock_state(h,0)
end
