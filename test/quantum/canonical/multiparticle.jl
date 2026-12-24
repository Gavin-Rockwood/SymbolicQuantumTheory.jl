using Symbolics: @variables

function expected_multiparticle_ladder(labels, site, angle_over_pi)
    ladder = zeros(ComplexF64, length(labels), length(labels))
    for (column, occupation) in enumerate(labels)
        n = occupation[site]
        iszero(n) && continue
        lowered = ntuple(i -> occupation[i] - (i == site), length(occupation))
        row = findfirst(==(lowered), labels)
        row === nothing && continue
        prefix = sum(occupation[i] for i in 1:site-1; init=0)
        ladder[row,column] = sqrt(n) * cispi(-angle_over_pi * prefix)
    end
    return ladder
end

multiparticle_test_matrix(op, basis, labels) =
    ComplexF64.(numerical.(operator_matrix(op, basis; labels)))

@testset "Ordered multiparticle ladder matrices" begin
    model = multiparticle(π/2, 2; max_occupation=2, name=:capped_phase_modes)
    labels = [(n1,n2) for n1 in 0:2 for n2 in 0:2]
    lowering = [multiparticle_test_matrix(model.a[k], model.fock, labels) for k in 1:2]
    raising = [multiparticle_test_matrix(model.a[k]', model.fock, labels) for k in 1:2]
    for site in 1:2
        expected = expected_multiparticle_ladder(labels, site, 1//2)
        @test lowering[site] ≈ expected
        @test raising[site] ≈ expected'
        @test operator_matrix(model.N[site], model.fock; labels) ==
              [row == col ? labels[col][site] : 0 for row in eachindex(labels), col in eachindex(labels)]
        @test operator_matrix(model.Pmax[site], model.fock; labels) ==
              [row == col && labels[col][site] == 2 ? 1 : 0 for row in eachindex(labels), col in eachindex(labels)]
    end

    @test lowering[1]*raising[2] ≈ im * raising[2]*lowering[1]
    @test lowering[2]*raising[1] ≈ -im * raising[1]*lowering[2]

    occupied = model.fock(1 => 1, 2 => 1)
    first_only = model.fock(1 => 1)
    top = model.fock(1 => 1, 2 => 2)
    @test simplify(model.a[2] * occupied) == -im * first_only
    phase = simplify(first_only' * model.a[2] * occupied)
    @test phase == -im && !(real(phase) isa AbstractFloat)
    @test simplify(occupied' * model.a[2]' * first_only) == im
    @test simplify(model.a[2]' * top) == simplify(0 * top)
    @test simplify(model.Pmax[2] * top) == top
    @test simplify(model.Pmax[2] * occupied) == simplify(0 * occupied)

    rebound = model(:copied_phase_modes)
    @test rebound.space != model.space
    @test simplify(rebound.a[2]' * rebound.fock(1 => 1)) == im * rebound.fock(1 => 1, 2 => 1)
    @test_throws DimensionMismatch model.a[2] * rebound.vacuum
end

@testset "Occupation caps and exact specializations" begin
    empty = multiparticle(π/2, 2; max_occupation=0, name=:empty_phase_modes)
    @test empty.fock() == empty.vacuum
    @test_throws ArgumentError empty.fock(2 => 1)
    for op in (empty.a[1], empty.a[2]', empty.N[2])
        result = simplify(op * empty.vacuum)
        @test result == simplify(0 * empty.vacuum)
        @test quantum_role(result) === :ket
        @test codomain(result) == Set((empty.space,))
    end
    @test simplify(empty.Pmax[2] * empty.vacuum) == empty.vacuum
    @test operator_matrix(empty.Pmax[2], empty.fock; labels=[(0,0)]) == [1;;]
    @test simplify(empty.vacuum' * empty.a[2] * empty.a[2]' * empty.vacuum) === 0

    fermions = FermionModes(:reference_hardcore_modes, 2)
    hardcore = multiparticle(π, 2; max_occupation=1, name=:hardcore_phase_modes)
    pseudo = multiparticle(π, 2; name=:unbounded_pseudo_modes)
    bosons = BosonModes(:reference_ordinary_modes, 2)
    ordinary = multiparticle(0, 2; name=:ordinary_phase_modes)
    two_levels = [(n1,n2) for n1 in 0:1 for n2 in 0:1]
    three_levels = [(n1,n2) for n1 in 0:2 for n2 in 0:2]
    for site in 1:2
        @test operator_matrix(hardcore.a[site], hardcore.fock; labels=two_levels) ==
              operator_matrix(fermions.c[site], fermions.fock; labels=two_levels)
        @test isequal(operator_matrix(ordinary.a[site], ordinary.fock; labels=three_levels),
            operator_matrix(bosons.a[site], bosons.fock; labels=three_levels))
        @test multiparticle_test_matrix(pseudo.a[site], pseudo.fock, three_levels) ≈
              expected_multiparticle_ladder(three_levels, site, 1)
    end

    @test simplify(pseudo.a[2] * pseudo.fock(1 => 1, 2 => 1)) == -pseudo.fock(1 => 1)
    @test simplify(pseudo.a[2]' * pseudo.fock(2 => 3)) == 2 * pseudo.fock(2 => 4)
    @test simplify(hardcore.a[2]' * hardcore.fock(2 => 1)) == simplify(0 * hardcore.fock(2 => 1))
    @test_throws ArgumentError hardcore.fock(1 => 2)
    @test_throws ArgumentError multiparticle(0, 2; max_occupation=-1)
    @test_throws ArgumentError multiparticle(0, 2; max_occupation=3//2)
    @test_throws ArgumentError multiparticle(im, 2)
    @test_throws ArgumentError multiparticle(Inf, 2)
end

@testset "Non-special angles and sparse occupations" begin
    angle = 0.37
    modes = multiparticle(angle, 3; name=:sparse_phase_modes)
    initial = modes.fock(; default=1)
    lowered = modes.fock(3 => 0; default=1)
    phase = simplify(lowered' * modes.a[3] * initial)
    @test ComplexF64(numerical(phase)) ≈ exp(-2im * angle)

    near_pi = nextfloat(Float64(π))
    nearby = multiparticle(near_pi, 2; name=:near_pi_modes)
    source, target = nearby.fock(1 => 1, 2 => 1), nearby.fock(1 => 1)
    amplitude = ComplexF64(numerical(simplify(target' * nearby.a[2] * source)))
    @test amplitude ≈ exp(-im * near_pi)
    @test !iszero(imag(amplitude))
end

@testset "Symbolic sites, capacities, and phase" begin
    @variables θ L i
    model = multiparticle(θ, L; name=:symbolic_phase_modes)
    @test !satisfies(model.space, FiniteDimensional(ComplexField()))
    @test simplify(model.a[i]' * model.vacuum) == model.fock(i => 1)
    @test free_indices(simplify(model.a[i]' * model.vacuum)) == Set((i,))
    @test_throws ArgumentError model.a[L+1]
    @test_throws ArgumentError model.fock(L+1 => 1)
    open_sites = multiparticle(π/2; name=:unspecified_phase_sites)
    @test simplify(open_sites.a[i]' * open_sites.vacuum) == open_sites.fock(i => 1)
    ordered_pair = open_sites.fock(i => 1, i+1 => 1)
    @test simplify(open_sites.a[i+1] * ordered_pair) == -im * open_sites.fock(i => 1)
    unresolved_order = open_sites.a[i] * open_sites.fock(2 => 1, 3 => 1)
    @test simplify(unresolved_order) == unresolved_order

    initial, target = model.fock(1 => 1, 2 => 1), model.fock(1 => 1)
    amplitude = simplify(target' * model.a[2] * initial)
    @test simplify(substitute(QExpr(amplitude), θ => π/2)) === -im
    @test simplify(substitute(QExpr(amplitude), θ => π)) === -1

    number = sum(model.N[i], i)
    @test free_indices(number) == Set((L,))
    @test expand(number) === number
    @test expand(substitute(number, Dict(L => 2))) == model.N[1] + model.N[2]
end
