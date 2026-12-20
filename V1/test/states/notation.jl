using Latexify: latexify

@testset "state family notation" begin
    tex(x) = String(latexify(x; env=:raw))
    H = ContinuousSpace(:oscillator)
    @variables q k α j m
    number = fock_state(H, 1)
    position = position_state(H, q)
    momentum = momentum_state(H, k)
    coherent = coherent_state(H, α)
    @test repr(number) == "|1⟩"
    @test tex(number) == raw"\left|1\right\rangle"
    @test repr(position) == "|q⟩_x"
    @test tex(position) == raw"\left|q\right\rangle_{x}"
    @test repr(momentum) == "|k⟩_p"
    @test tex(momentum) == raw"\left|k\right\rangle_{p}"
    @test repr(coherent) == "|α⟩_coh"
    @test tex(coherent) == raw"\left|\alpha\right\rangle_{\mathrm{coh}}"
    @test repr(coherent_state(H, 1)) != repr(number)
    @test tex(coherent_state(H, 1)) != tex(number)
    J = HilbertSpace(:J; algebra=angular_momentum_algebra())
    angular = ket(eigenfamily(J, :angular_momentum), j, m)
    @test repr(angular) == "|j, m⟩"
    @test tex(angular) == raw"\left|j, m\right\rangle"
    @test repr(position') == "_x⟨q|"
    @test tex(position') == raw"{}_{x}\left\langle q\right|"
    @test repr(number') == "⟨1|"
    @test bra(eigenfamily(H, :position), q) == position'

    generic = EigenFamily(H, :energy)
    state = ket(generic, 2, 3; degeneracy=:d)
    @test repr(state) == "|2, 3; d⟩_energy"
    @test tex(state) == raw"\left|2, 3; d\right\rangle_{\mathrm{energy}}"
    custom = EigenFamily(H, :energy; notation=StateNotation(qualifier=:E, roman=false))
    @test repr(ket(custom, 2)) == "|2⟩_E"
    @test tex(ket(custom, 2)) == raw"\left|2\right\rangle_{E}"
    bare = EigenFamily(H, :energy; notation=StateNotation())
    @test repr(ket(bare, 2)) == "|2⟩"
    @test repr(ket(:ψ,H)) == "|ψ⟩"
    @test repr(ket(:ψ,H)') == "⟨ψ|"

    # Cross-family formal overlaps retain qualifiers on their respective sides,
    # even when Symbolics represents the value through real/imaginary parts.
    cross = overlap(position, momentum)
    @test occursin("_x", repr(cross)) && occursin("_p", repr(cross))
    @test occursin("_{x}", tex(cross)) && occursin("_{p}", tex(cross))
    @test !occursin("position:", tex(cross))
    @test !occursin("momentum:", repr(cross))
    # Quantum display restores the requested orientation of a complete overlap,
    # while native Complex{Num} arithmetic retains a directed complex term.
    cross_before = (hash(cross),repr(cross))
    @test repr(QuantumDisplay(cross)) == "_x⟨q|k⟩_p"
    @test tex(QuantumDisplay(cross)) == raw"{}_{x}\left\langle q \middle| k \right\rangle_{p}"
    @test repr(QuantumDisplay(conj(cross))) == "_p⟨k|q⟩_x"
    @test tex(QuantumDisplay(conj(cross))) == raw"{}_{p}\left\langle k \middle| q \right\rangle_{x}"
    @test isequal(simplify(conj(cross)),overlap(momentum,position))
    @test cross isa QExpr && isscalar(cross)
    native_cross=collapse_scalars(cross)
    @test native_cross isa Complex{Num}
    @test tex(QuantumDisplay(real(native_cross))) == tex(real(native_cross))
    @test tex(QuantumDisplay(imag(native_cross))) == tex(imag(native_cross))
    @test tex(QuantumDisplay(1+2im)) == tex(1+2im)
    @test occursin(raw"{}_{x}\left\langle q \middle| k \right\rangle_{p}",tex(cross*operators(H).n))
    @test (hash(cross),repr(cross)) == cross_before
    @test occursin(raw"\mathrm{energy}", tex(overlap(ket(generic,1),ket(generic,2))))

    before = (hash(position), signature(position), position.atom.key, position.atom.data.labels)
    repr(position); tex(position); repr(position'); tex(cross)
    @test before == (hash(position), signature(position), position.atom.key, position.atom.data.labels)
    @test eigenfamily(H, :number) == eigenfamily(H, :number)
    @test fock_state(H, 1) == number
    @test normalization_convention(position) isa DeltaNormalized
    @test repr(substitute(position,Dict(q=>2))) == "|2⟩_x"
    @test repr(substitute(coherent,Dict(α=>1))) == "|1⟩_coh"
    @test simplify(operators(H).n*number) == number
    @test !isequal(collapse_scalars(overlap(number,coherent_state(H,1))),1)
end
