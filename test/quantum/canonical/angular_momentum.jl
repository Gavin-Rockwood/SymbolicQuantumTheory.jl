using Symbolics: @variables, value

function angular_momentum(; hbar=1)
    ℏ = hbar
    @algebra AngularMomentum begin
        @operator J² Jz J₊ J₋
        @commutators begin
            [Jz, J₊] => ℏ * J₊
            [Jz, J₋] => -ℏ * J₋
            [J₊, J₋] => 2ℏ * Jz
        end
        @basis jm(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
            @eigen J² => ℏ^2 * j * (j + 1)
            @eigen Jz => ℏ * m
            @action J₊ => ℏ * sqrt((j - m) * (j + m + 1)) * jm(j, m + 1)
            @action J₋ => ℏ * sqrt((j + m) * (j - m + 1)) * jm(j, m - 1)
        end
    end
    (; J², Jz, J₊, J₋, jm) = AngularMomentum
    return (; H=AngularMomentum.space, J², Jz, J₊, J₋, jm, AngularMomentum)
end

@testset "Structured angular-momentum labels and symbolic actions" begin
    @variables j m ℏ
    (; H, J², Jz, J₊, J₋, jm, AngularMomentum) = angular_momentum(; hbar=ℏ)
    state = jm(j, m)
    @test state == ket((j, m), AngularMomentum; basis=:jm)
    @test state != ket((j, m), H; properties=generate_map(state).properties)
    @test hash(state) == hash(ket((j, m), AngularMomentum; basis=:jm))
    label = only(generate_map(state).arguments)
    @test SymbolicQuantumTheory.basis_name(label) === :jm
    @test isequal(SymbolicQuantumTheory.basis_indices(label), (j, m))
    @test state != jm(j, m + 1)
    @test jm(3 // 2, -1 // 2) != jm(1 // 2, -1 // 2)
    @test codomain(generate_map(jm(3 // 2, -1 // 2))) == H
    @test codomain(generate_map(jm(1 // 2, -1 // 2))) == H
    @test occursin(raw"\lvert{j,m}\rangle$$", repr(MIME"text/latex"(), state))
    @test occursin(raw"\langle{j,m}\rvert$$", repr(MIME"text/latex"(), state'))
    @test occursin(raw"\langle{j,m}\mid{j,m}\rangle$$", repr(MIME"text/latex"(), state' * state))
    @test occursin(raw"\lvert{\frac{3}{2},-\frac{1}{2}}\rangle$$",
                   repr(MIME"text/latex"(), jm(3 // 2, -1 // 2)))
    @test_throws ArgumentError ket((), H)
    @test_throws ArgumentError ket(([],), H)
    @test_throws ArgumentError jm(1 // 3, 0)
    @test_throws ArgumentError jm(3 // 2, 0)
    @test_throws ArgumentError jm(1, 2)
    @test_throws ArgumentError jm(-1, 0)
    @test_throws ArgumentError jm(j, -j - 1)
    @test_throws ArgumentError jm(j, j + 1)
    @test_throws ArgumentError jm(j, j - 1 // 2)
    @test_throws ArgumentError jm(j, 1 // 3)

    raised = (ℏ * sqrt((j - m) * (j + m + 1))) * jm(j, m + 1)
    lowered = (ℏ * sqrt((j + m) * (j - m + 1))) * jm(j, m - 1)
    @test simplify(J₊ * state) == raised
    @test simplify(J₋ * state) == lowered
    @test simplify(Jz * state) == (ℏ * m) * state
    casimir_action = simplify(J² * state)
    @test casimir_action == (ℏ^2 * (j + j^2)) * state
    @test simplify(casimir_action) == casimir_action
    @test simplify(state' * state) == 1
    @test simplify(jm(j, m + 1)' * state) == 0
    @test evaluate(generate_map(J₊), ket_vector(state), AngularMomentum.core) == ket_vector(raised)
    @test evaluate(generate_map(J₋), ket_vector(state), AngularMomentum.core) == ket_vector(lowered)

    @test isequal(simplify(jm(3 // 2, 1 // 2)' * J₊ * jm(3 // 2, -1 // 2)), 2ℏ)
    @test simplify(jm(1, 1)' * jm(3 // 2, 1 // 2)) == 0
    @test simplify(jm(3 // 2, 1 // 2)' * jm(1, 1)) == 0
    @test ket_vector(simplify(J₊ * jm(1, 1))) == zero(H)
    @test ket_vector(simplify(J₊ * jm(0, 0))) == zero(H)
    @test ket_vector(simplify(J₋ * jm(0, 0))) == zero(H)
    @test ket_vector(simplify(J₊ * jm(j, j))) == zero(H)
    @test ket_vector(simplify(J₋ * jm(j, -j))) == zero(H)
end

@testset "Ordered ladder actions and Casimir on several spins" begin
    (; H, J², Jz, J₊, J₋, jm, AngularMomentum) = angular_momentum()
    @test simplify(commutator(Jz, J₊)) == J₊
    @test simplify(commutator(Jz, J₋)) == -1 * J₋
    @test simplify(commutator(J₊, J₋)) == 2 * Jz
    labels = ((3 // 2, -3 // 2), (3 // 2, -1 // 2), (3 // 2, 3 // 2), (1, 0), (0, 0))
    for (j, m) in labels
        state = jm(j, m)
        up_down = value(simplify(state' * J₊ * J₋ * state))
        down_up = value(simplify(state' * J₋ * J₊ * state))
        z_square = value(simplify(state' * Jz * Jz * state))
        casimir = value(simplify(state' * J² * state))
        @test isequal(up_down, j * (j + 1) - m * (m - 1))
        @test isequal(down_up, j * (j + 1) - m * (m + 1))
        @test isequal(up_down - down_up, 2m)
        @test isequal(z_square, m^2)
        @test isequal(casimir, z_square + (up_down + down_up) / 2)
    end
    @test ket_vector(simplify(J₋ * jm(3 // 2, -3 // 2))) == zero(H)
    @test ket_vector(simplify(J₊ * jm(3 // 2, 3 // 2))) == zero(H)
end
