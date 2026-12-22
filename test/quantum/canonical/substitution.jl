using Symbolics: @variables, Symbolics

@testset "Simultaneous quantum substitution" begin
    @algebra SubstitutionMode begin
        @hermitian N
        @operator a create
        @adjoints a => create
        @basis number(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * number(n - 1)
            @action create => sqrt(n + 1) * number(n + 1)
        end
    end
    q1, q2 = SubstitutionMode(:substitution_q1), SubstitutionMode(:substitution_q2)
    (; N, a, create) = q1
    @variables ω χ λ
    H = ω * N + χ * (N * N)
    position = a + a'
    changed = substitute(H, N => position)
    @test SymbolicQuantumTheory.substitute === Symbolics.substitute
    @test changed isa QExpr
    @test changed == ω * position + χ * (position * position)
    @test changed.algebra === q1.N.algebra
    @test changed.arguments[2].arguments == (QExpr(χ), position, position)
    @test substitute(N * a * N, N => position).arguments == (position, a, position)
    @test substitute(N * a + a * N, N * a => create) == create + a * N
    @test substitute(H, a => N) === H
    @test substitute(N, N => N + a) == N + a
    @test substitute(N * a, Dict(N => a, a => N)) == a * N
    @test substitute(N, Dict(N => position, a => N)) == position
    @test substitute(H, Dict(N => position, ω => λ, χ => 2)) ==
          λ * position + 2 * (position * position)
    mixed = substitute((ω + χ^2) * N, Dict(χ => λ, N => χ * position))
    @test mixed.arguments == (QExpr(ω + λ^2), QExpr(χ), position)

    @testset "Contiguous ordered substitution" begin
        @test substitute(N * a * N * a, N * a => create) == create * create
        @test substitute(N + a + N + a, N + a => create) == create + create
        @test substitute(a * N * create, N * a => create) == a * N * create
        @test substitute(a + N + create, N + a => create) == a + N + create

        product_rules = Dict(N * a => create, N * a * create => N, N * create => a)
        @test substitute(N * a * create * N * a, product_rules) == N * create
        sum_rules = Dict(N + a => create, N + a + create => N, N + create => a)
        @test substitute(N + a + create + N + a, sum_rules) == N + create

        overlapping_products = Dict(N * a => create, a * create * a => N)
        @test substitute(N * a * create * a, overlapping_products) == create * create * a
        overlapping_sums = Dict(N + a => create, a + create + a => N)
        @test substitute(N + a + create + a, overlapping_sums) == create + create + a

        @algebra SubstitutionCharge begin
            @hermitian N
            @unitary S
            @derived Jp = (S + S') / 2
            @basis charge(n ∈ ℤ) begin
                @eigen N => n
                @action S => charge(n + 1)
            end
        end
        old, new = SubstitutionCharge(:old_charge), SubstitutionCharge(:new_charge)
        H1 = ω * old.N * old.N - χ * old.Jp
        expected = ω * new.N * new.N - χ * new.Jp
        moved_H = substitute(H1, Dict(old.N => new.N, old.Jp => new.Jp))
        @test moved_H == expected
        @test moved_H.algebra === new.N.algebra
        @test domain(moved_H) == codomain(moved_H) == Set((new.space,))
        @test isequal(simplify(new.charge(1)' * moved_H * new.charge(1)), ω)
    end

    symbolic_level = q1.number(λ)
    @test substitute(symbolic_level, λ => 2) == q1.number(2)
    @test_throws ArgumentError substitute(symbolic_level, λ => -1)

    vacuum = q1.number(0)
    @test isequal(simplify(vacuum' * changed * vacuum), χ)
    @test simplify(vacuum' * H * vacuum) == 0
    @test substitute(a', create => N) == N
    @test substitute(a', a => N) == create
    expr = adjoint(a * N; auto=false)
    @test substitute(expr, N => position) == adjoint(a * position; auto=false)

    @algebra AlternateSubstitutionMode begin
        @hermitian M
        @basis level(n ∈ ℕ₀) begin
            @eigen M => 2n
        end
    end
    other = AlternateSubstitutionMode(:substitution_other)
    original = N * q1.number(1)
    moved_operator = substitute(N, N => other.M)
    @test moved_operator == other.M
    @test moved_operator.algebra === other.M.algebra
    same_space_other = AlternateSubstitutionMode(q1.space)
    @test substitute(N, N => same_space_other.M).algebra === same_space_other.M.algebra
    moved = substitute(original, Dict(N => other.M, q1.number(1) => other.level(1)))
    @test moved == other.M * other.level(1)
    @test moved.algebra === other.M.algebra
    @test simplify(moved) == 2 * other.level(1)
    @test_throws DimensionMismatch substitute(original, N => other.M)
    @test_throws DimensionMismatch substitute(original, q1.number(1) => other.level(1))
    @test_throws DimensionMismatch substitute(original, q1.number(1) => N)

    joint = (N + q2.N) * (q1.number(1) * q2.number(2))
    moved_joint = substitute(joint, Dict(N => other.M, q1.number(1) => other.level(1)))
    @test simplify(moved_joint) == 4 * (other.level(1) * q2.number(2))
    @test domain(moved_joint) == Set()
    @test codomain(moved_joint) == Set((other.space, q2.space))
end
