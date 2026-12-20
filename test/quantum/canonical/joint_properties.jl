@testset "Joint quantum properties use scoped local evidence" begin
    H = HilbertSpace(:property_left)
    K = HilbertSpace(:property_right; dimension=2)
    U = operator(:U, H; properties=(Unitary(),))
    V = operator(:V, K; properties=(Unitary(),))
    W = operator(:W, K)
    I_K = operator(identitymap(K))
    k = ket(basis_vector(K, 1))
    P = k * k'

    @test satisfies(U * V, Unitary())
    @test satisfies(V * U, Unitary())
    @test !satisfies(U + V, Unitary())
    @test satisfies(P, OrthogonalProjection())
    @test satisfies(I_K - P, OrthogonalProjection())
    @test !satisfies(I_K / 2, OrthogonalProjection())
    undecided = operator(:undecided, H)
    @test !satisfies(undecided, Bounded())
    @test !satisfies(undecided * W, Bounded())

    scope = extend(Relations(), Assumption(generate_map(W), Unitary()))
    @test satisfies(U * W, Unitary(), scope)
    @test !satisfies(U * W, Unitary())
    @test !satisfies(U + W, Unitary(), scope)
    @test !satisfies(V + W, Unitary(), scope)

    angle = Point(Space(:JointPhaseParameter), :θ)
    guarded = unit_phase(angle) * (U * V)
    @test !satisfies(guarded, Unitary())
    phase_scope = extend(Relations(), Assumption(angle, Membership(RealField())))
    @test satisfies(guarded, Unitary(), phase_scope)
    @test !satisfies(guarded, Unitary())
end
