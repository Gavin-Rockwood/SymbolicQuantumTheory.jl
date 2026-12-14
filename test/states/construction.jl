@testset "unified state construction" begin
    H = HilbertSpace(:H)
    psi = ket(:psi, H)
    @test psi != ket(:psi, H)
    @test signature(psi) == Signature(H, ())
    @test normalization_convention(psi) isa UnitNorm
    @test collapse_scalars(psi'*psi) == 1
    unspecified = ket(:unspecified, H; normalized=false)
    @test normalization(unspecified) === false
    @test normalization_convention(unspecified) isa UnspecifiedNorm
    @test !isequal(collapse_scalars(unspecified'*unspecified), 1)
    @test signature(bra(:b, H)) == Signature((), H)

    family = EigenFamily(H, :family; validator=labels -> length(labels)==1 && only(labels)>=0)
    member = ket(family, 2)
    @test member == ket(family, 2)
    @test hash(member) == hash(ket(family, 2))
    @test member != ket(family, 2; degeneracy=:other)
    @test member != ket(EigenFamily(H, :family), 2)
    @test normalization_convention(member) isa UnitNorm
    @test normalization_convention(ket(family, 2; normalized=false)) isa UnspecifiedNorm
    @test bra(family, 2) == member'
    @test_throws ArgumentError ket(family, -1)
    @test_throws ArgumentError bra(family, -1)

    oscillator = ContinuousSpace(:oscillator)
    @test fock_state(oscillator, 2) == ket(eigenfamily(oscillator, :number), 2)
    @test position_state(oscillator, 1) == ket(eigenfamily(oscillator, :position), 1)
    @test momentum_state(oscillator, 1) == ket(eigenfamily(oscillator, :momentum), 1)
    @test coherent_state(oscillator, 1im) == ket(eigenfamily(oscillator, :coherent), 1im)
    @variables q
    generalized = position_state(oscillator, q)
    @test normalization_convention(generalized) isa DeltaNormalized
    @test normalization_convention(substitute(generalized, Dict(q=>1))) isa DeltaNormalized
    @test substitute(generalized, Dict(q=>1)) == position_state(oscillator, 1)
    @test_throws ArgumentError ket(eigenfamily(oscillator, :position), 0; normalized=true)
    @test_throws ArgumentError bra(eigenfamily(oscillator, :momentum), 0; normalized=true)
    @test !isequal(collapse_scalars(overlap(generalized, generalized)), 1)
    @test normalization_convention(2member) isa UnspecifiedNorm
    @test normalization_convention(im*member) isa UnitNorm
end
