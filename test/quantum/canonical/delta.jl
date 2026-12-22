using Symbolics: @variables, Num

@testset "Kronecker deltas and basis overlaps" begin
    @variables n m j k
    @test delta(2, 2) === 1
    @test delta(2, 3) === 0
    @test delta(:up, :up) === 1
    @test delta(:up, :down) === 0
    @test delta(n, n) === 1
    @test delta(n, n + 1) === 0
    @test delta((n, 1), (m, 0)) === 0
    @test delta((n, 1), (m, 1)) == delta(n, m)
    δ = delta(n, m)
    @test δ isa Point
    @test δ == delta(m, n)
    @test hash(δ) == hash(delta(m, n))
    @test conj(δ) == δ
    @test free_indices(δ) == Set((n, m))
    @test free_indices(delta((n, j), (m, k))) == Set((n, m, j, k))
    @test sprint(show, δ) == "δ(n, m)"
    @test occursin(raw"\delta_{n,m}", repr(MIME"text/latex"(), δ))

    n_zero = Relations(equations=(Equation(n, Num(0)),))
    replaced, _ = substitute(δ, n, Num(0), n_zero)
    @test replaced == delta(0, m)
    @test simplify(δ, n_zero) == delta(0, m)
    equal = Relations(equations=(Equation(n, m),))
    @test simplify(δ, equal) === 1

    @algebra DeltaBasis begin
        @operator S
        @basis z(k ∈ ℤ) begin
            @action S => z(k + 1)
        end
        @basis x(k ∈ ℤ) begin
        end
        @family normalized(k ∈ ℤ) begin
            @normalized
        end
    end
    (; z, x, S, normalized) = DeltaBasis
    @test simplify(z(n)' * z(m)) == δ
    @test simplify(z(n)' * z(n + 1)) === 0
    @test simplify(z(n)' * S * z(m)) == delta(n, m + 1)
    @test simplify(z(n)' * x(m)) != δ
    @test simplify(normalized(n)' * normalized(m)) != δ

    held = sum(:i, ℤ) do i
        z(i)' * z(m)
    end
    @test free_indices(held) == Set((m,))
    @test simplify(held) isa SymbolicQuantumTheory.BoundQuantumSum
    @test simplify(held, Relations(assumptions=(Assumption(m, IndexMembership(ℤ)),))) === 1
    @test simplify(substitute(held, Dict(m => 2))) === 1
    @test simplify(expand(substitute(sum(i -> delta(i, m), :i, 0:2), Dict(m => 1)))) === 1

    H = HilbertSpace(:delta_abstract_basis)
    abstract_basis = only(tr(operator(:A, H)).summand.bases)
    @test simplify(abstract_basis(n)' * abstract_basis(m)) == δ
end
