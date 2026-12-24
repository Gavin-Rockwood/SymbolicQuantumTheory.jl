using Symbolics: @variables

@testset "Particle numbers from occupation declarations" begin
    @variables i j L weight
    b = BosonModes(:particle_number_dense, 2)
    f = FermionModes(:particle_number_fermions, 2)
    sparse = BosonModes(:particle_number_sparse)
    formal = BosonModes(:particle_number_symbolic_count, L)
    hard = multiparticle(π/2, 2; max_occupation=2, name=:particle_number_bounded)
    @test particle_number(b.vacuum) === 0
    @test particle_number(b.fock(1 => 1, 2 => 2)) === 3
    @test particle_number(f.fock(1 => 1, 2 => 1)) === 2
    @test particle_number(b.fock(2 => 0; default=4)) === 4
    @test particle_number(b.fock(i => 0; default=4)) === 4
    @test particle_number(b.fock(i => 0, j => 1; default=4)) === nothing
    @test particle_number(sparse.fock(3 => 1, 8 => 2)) === 3
    @test particle_number(sparse.fock(i => 3)) === 3
    @test particle_number(sparse.fock(i => 3, j => 1)) === nothing
    @test particle_number(sparse.fock(i => 3, 2 => 1)) === nothing
    @test particle_number(sparse.fock(2 => 1; default=3)) === nothing
    @test particle_number(formal.fock(2 => 1; default=3)) === nothing
    @test particle_number(formal.fock(2 => 1)) === 1
    @test particle_number(formal.vacuum) === 0
    @test particle_number(b.fock(1 => typemax(Int), 2 => typemax(Int))) == 2big(typemax(Int))

    left, right = b.fock(1 => 1), b.fock(2 => 1)
    @test particle_number(weight * left) === 1
    @test particle_number(-left + weight * right) === 1
    @test particle_number(b.vacuum + weight * right) === nothing
    @test particle_number(left + 0 * b.vacuum) === 1
    @test particle_number(0 * left) === nothing
    @test particle_number(left') === nothing
    @test particle_number(left * f.vacuum) === nothing
    @test particle_number(ket(:unverified, b.space)) === nothing

    @test particle_number(b.a[1]' * left) === 2
    @test particle_number(b.a[1] * left) === 0
    @test particle_number(b.a[2] * left) === nothing
    @test particle_number(b.a[1] * b.vacuum) === nothing
    @test particle_number(b.a[1]' * b.a[2] * right) === 1
    @test particle_number(b.a[1]' * b.a[2] * left) === nothing
    @test particle_number(b.a[1]^2 * b.fock(1 => 2)) === 0
    @test particle_number(b.a[2]^2 * b.fock(1 => 2)) === nothing
    @test particle_number(b.N[1] * left) === 1
    @test particle_number(b.N[1] * right) === nothing
    @test particle_number(hard.a[1]' * hard.fock(1 => 2)) === nothing
    @test particle_number(hard.Pmax[1] * hard.fock(1 => 2)) === 2
    @test particle_number(hard.Pmax[1] * hard.fock(2 => 1)) === nothing

    held = sum(i * b.fock(2 => 1), i, (1, 2))
    @test particle_number(held) === 1
    @test particle_number(rename_index(held, :i => :site)) === 1
    uninspected = sum(:i, 1:2) do _
        error("a grading query must not evaluate the callback")
    end
    @test particle_number(uninspected) === nothing
end

@testset "Particle changes on a single occupation system" begin
    @variables i j L weight
    b = BosonModes(:particle_change_dense, 2)
    sparse = multiparticle(π/2, L; max_occupation=2, name=:particle_change_symbolic)
    hard = FermionModes(:particle_change_hard_core, 2)
    empty = multiparticle(π/2, 2; max_occupation=0, name=:particle_change_zero_cap)
    @test particle_change(b.a[i]) === -1
    @test particle_change(b.a[i]') === 1
    @test particle_change(b.N[i]) === 0
    @test particle_change(hard.Pmax[i]) === 0
    @test particle_change(empty.a[1]') === 1
    @test particle_change(sparse.a[i]' * sparse.a[j]) === 0
    @test particle_change(weight * b.a[1]' * b.a[1] * b.a[2]) === -1
    @test particle_change(b.a[1] + b.a[2]) === -1
    @test particle_change(b.a[1]' + b.a[2]) === nothing
    @test particle_change(b.a[1]' + 0 * b.a[2]) === 1
    @test particle_change(0 * b.a[2]) === nothing
    @test particle_change((b.a[1] * b.a[2])') === 2
    @test particle_change(b.a[1]^3) === -3
    @test particle_change(b.a[1]^0) === 0
    @test particle_change(b.a[1]^weight) === nothing
    @test particle_change(b.a[1] * hard.c[1]') === nothing
    unknown = operator(:a, b.space)
    @test particle_change(unknown) === nothing
    @test particle_change(b.a[1] + unknown) === nothing
    @test particle_change(b.vacuum) === nothing
    @test particle_change(b.vacuum * b.vacuum') === nothing

    held = sum(sparse.a[i]' * sparse.a[j], (i, j))
    @test particle_change(held) === 0
    @test particle_change(substitute(held, Dict(L => 2))) === 0
    @test particle_change(sum(b.a[i] + b.a[1]', i, 1:2)) === nothing
    @test particle_change(sum(b.a[i], i, ())) === nothing
    @test particle_change(sum(k -> k == 1 ? b.a[1] : b.a[2]', :k, 1:2)) === nothing
end
