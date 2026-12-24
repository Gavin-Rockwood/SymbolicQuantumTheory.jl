function invariant_cases()
    @testset "Finite qubit arrays" begin
        a, b = ReferenceQubit(:array_first), ReferenceQubit(:array_second)
        a0, a1, b0, b1 = a.state(0), a.state(1), b.state(0), b.state(1)
        z0, z1 = [1, 0], [0, 1]
        X, Z = [0 1; 1 0], [1 0; 0 -1]
        amp = (2-im)//3
        ψ = a0*b0 + amp*a1*b1
        bell = kron(z0, z0) + amp*kron(z1, z1)
        @test simplify(ψ' * a.X * b.X * ψ) == bell' * kron(X, X) * bell
        @test simplify(ψ' * a.Z * b.Z * ψ) == bell' * kron(Z, Z) * bell
        for (symbolic, dense) in ((a0 * a1' * b.Z, kron(z0*z1', Z)),
                                  (a.skew(1) * a.skew(0)' * b.X,
                                   kron([3//5, 4//5]*[4//5, -3//5]', X)))
            bra, vector = a0*b1 + im*a1*b1, kron(z0,z1) + im*kron(z1,z1)
            @test simplify(bra' * symbolic * ψ) == vector' * dense * bell
        end
        @test simplify(a.skew(1)' * a0) == [3//5, 4//5]' * z0

        p = a0*b1
        vector = kron(z0,z1)
        correlated = a0*b0 + a1*b1
        @test simplify(p' * correlated) === vector' * (kron(z0,z0) + kron(z1,z1))
        @test simplify(p' * (a0+a1) * (b0+b1)) === vector' * kron(z0+z1, z0+z1)
        @test simplify(a0' * correlated) == b0
        @test simplify(ψ' * (ψ - (b0*a0 + amp*b1*a1))) === 0
    end

    @testset "Oscillator occupation formulas" begin
        b = BosonModes(:reference_oscillator, 2)
        a = b.a(1)
        for n in (0, 1, 2, 7)
            ψ = b.fock(1 => n, 2 => 2)
            @test simplify(ψ' * a' * a * ψ) === n
            @test simplify(ψ' * a * a' * ψ) === n+1
            @test simplify(ψ' * a' * a' * a * a * ψ) === n*(n-1)
        end
    end

    @testset "Fermionic signs on one indexed system" begin
        f = FermionModes(:reference_fermion, 2)
        occupied = f.fock(1 => 1, 2 => 1)
        states = (f.vacuum, f.fock(2 => 1), f.fock(1 => 1), occupied)
        c1 = [0 0 1 0; 0 0 0 1; 0 0 0 0; 0 0 0 0]
        c2 = [0 1 0 0; 0 0 0 0; 0 0 0 -1; 0 0 0 0]
        for (i, left) in enumerate(states), (j, right) in enumerate(states)
            @test simplify(left' * f.c(1) * f.c(2) * right) === (c1*c2)[i,j]
            @test simplify(left' * f.c(2) * f.c(1) * right) === (c2*c1)[i,j]
        end
    end
end

function scalar_coefficient_cases()
    @testset "Positive common factors in expanded coefficients" begin
        @variables ec_left ec_right ej_left ej_right coupling adjustment
        facts = Relations(positive=(ec_left, ec_right, ej_left, ej_right, coupling, adjustment))
        common = ec_left * ec_right
        prefactor = 8 * (1 + adjustment) * common / coupling
        expanded = (8 * common + 8 * ec_left * ec_right * adjustment) / coupling
        charge_scale(ec, ej) = 1 / (2 * (2 * ec / ej)^(1//4))
        scales = charge_scale(ec_left, ej_left) * charge_scale(ec_right, ej_right)
        expected = simplify(prefactor * scales, facts)
        @test isequal(simplify(expanded * scales, facts), expected)
        @test !isequal(simplify(expanded * scales, Relations()), expected)

        left = ReferenceQubit(:coefficient_left)
        right = ReferenceQubit(:coefficient_right)
        word = left.Z * right.Z
        for expression in (expanded * word, cos(left.Z) + expanded * word)
            @test isequal(simplify(coefficient(expression, word) * scales, facts), expected)
        end
    end
end
