using Symbolics: @variables

@testset "Held products preserve noncommuting gate order" begin
    @variables k n j
    @algebra HeldProductQubit HilbertSpace(:held_product_qubit; dimension=2) begin
        @operator U(k ∈ 1:2) :unitary
        @basis z(b ∈ 0:1) begin
            @action U(1) => (1 / sqrt(2)) * (z(b) - im * z(1 - b))
            @action U(2) => (1 / sqrt(2)) * (1 - im * (1 - 2b)) * z(b)
        end
    end
    (; U, z, space) = HeldProductQubit

    @test prod([1, 2, 3]) == 6
    @test prod(x -> x + 1, 1:3) == 24
    @test prod(x + 1 for x in 1:3) == 24

    forward = prod(U(k), k, 1:2)
    reverse = prod(U(k), k, 2:-1:1)
    both = prod(U(k), k, [2, 1, 1])
    @test forward isa QExpr
    @test quantum_role(forward) === :operator
    @test domain(forward) == codomain(forward) == Set((space,))
    @test forward != U(1) * U(2)
    @test expand(forward) == U(1) * U(2)
    @test expand(reverse) == U(2) * U(1)
    @test expand(both) == U(2) * U(1) * U(1)
    @test expand(both') == U(1)' * U(1)' * U(2)'
    @test expand(prod(U(k), k, (1, 1, 2))) != expand(both)
    @test_throws ArgumentError generate_map(forward)
    compound = prod(U(1) * U(k), k, (2, 1))
    @test expand(compound) == U(1) * U(2) * U(1) * U(1)
    @test expand(compound') == U(1)' * U(1)' * U(2)' * U(1)'
    @test_throws ArgumentError expand(both; max_terms=2)
    @test_throws ArgumentError prod(U(k), k, Set((1, 2)))
    @test_throws ArgumentError expand(prod(U(k), k, (3,)))

    @test quantum_role(forward * z(0)) === :ket
    @test expand(forward * z(0)) == U(1) * U(2) * z(0)
    @test only(operator_matrix(expand(forward), z; rows=[1], cols=[0])) ≈ (-1 - im) / 2
    @test only(operator_matrix(expand(reverse), z; rows=[1], cols=[0])) ≈ (1 - im) / 2

    empty = expand(prod(U(k), k, 1:0); max_terms=0)
    @test empty == operator(identitymap(space))
    @test simplify(empty * z(0)) == z(0)

    open_product = prod(U(k), k, index_range(1, n))
    @test expand(open_product) == open_product
    @test free_indices(open_product) == Set((n,))
    @test expand(substitute(open_product, Dict(n => 2))) == expand(forward)
    open_reverse = prod(U(k), k, index_range(n, -1, 1))
    @test expand(substitute(open_reverse', Dict(n => 2))) == U(1)' * U(2)'
    equivalent = prod(U(j), j, index_range(1, n))
    @test isequal(open_product, equivalent)
    @test hash(open_product) == hash(equivalent)
    renamed = rename_index(open_product, :k => :j)
    @test isequal(renamed, open_product)
    @test occursin("j", repr(MIME"text/plain"(), renamed))
    @test occursin(raw"\prod", repr(MIME"text/latex"(), forward))
    @test occursin("2:-1:1", repr(MIME"text/plain"(), reverse))
    @test occursin(raw"\rightarrow", repr(MIME"text/latex"(), reverse))
    @test occursin("reverse(2:-1:1)", repr(MIME"text/plain"(), reverse'))
    @test occursin(raw"\leftarrow", repr(MIME"text/latex"(), reverse'))
end

@testset "Held product scopes and scalar results" begin
    @variables k j a b
    @algebra HeldProductFamily begin
        @operator A(k, q)
    end
    (; A, space) = HeldProductFamily

    held = prod(A(k, a), k, index_range(1, b))
    capture_safe = substitute(held, Dict(a => k, b => k))
    @test free_indices(capture_safe) == Set((k,))
    @test expand(substitute(capture_safe, Dict(k => 2))) == A(1, 2) * A(2, 2)

    # The same name can be local to the body and free in its own upper bound.
    same_name = prod(A(k, a), k, index_range(1, k))
    @test free_indices(same_name) == Set((k, a))
    @test expand(substitute(same_name, Dict(k => 2, a => 3))) == A(1, 3) * A(2, 3)

    inner = prod(A(k, j), j, index_range(1, k))
    nested = prod(inner, k, 1:2)
    @test isempty(free_indices(nested))
    @test expand(nested) == A(1, 1) * A(2, 1) * A(2, 2)
    @test_throws ArgumentError expand(nested; max_terms=4)

    @test quantum_role(prod(k + 1, k, 0:2)) === :scalar
    @test expand(prod(k + 1, k, 0:2)) === 6
    @test expand(prod(k + 1, k, ())) === 1

    other = HilbertSpace(:held_product_other)
    transfer = ket(:destination, other) * bra(:source, space)
    @test_throws DimensionMismatch prod(transfer, k, 1:2)
end

@testset "Held integrals retain endpoints and local time variables" begin
    @variables t s u v a T
    @algebra HeldIntegralFamily begin
        @operator H(t, q)
    end
    (; H, space) = HeldIntegralFamily
    held = integral(H(t, a), t, (0, T))
    @test held isa QExpr
    @test quantum_role(held) === :operator
    @test domain(held) == codomain(held) == Set((space,))
    @test expand(held) == held
    @test simplify(held) == held
    @test_throws ArgumentError generate_map(held)
    @test held' == integral(H(t, a)', t, (0, T))
    @test free_indices(held) == Set((a, T))
    @test isequal(held, integral(H(u, a), u, (0, T)))
    @test hash(held) == hash(integral(H(u, a), u, (0, T)))
    renamed = rename_index(held, :t => :u)
    @test isequal(renamed, held)
    @test occursin("u", repr(MIME"text/plain"(), renamed))
    @test occursin(raw"\int_{0}^{T}", repr(MIME"text/latex"(), held))
    @test occursin(raw"\mathrm{d}", repr(MIME"text/latex"(), held))

    nested = integral(integral(H(t, s) * H(a, s), s, (0, t)), t, (0, T))
    @test free_indices(nested) == Set((a, T))
    capture_safe = substitute(nested, Dict(a => s, T => t))
    @test free_indices(capture_safe) == Set((s, t))
    @test capture_safe == integral(integral(H(u, v) * H(s, v), v, (0, u)), u, (0, t))
    @test substitute(integral(H(t, a), t, (0, t)), Dict(t => 2)) == integral(H(u, a), u, (0, 2))
    same_name = integral(integral(H(t, t), t, (0, t)), t, (0, T))
    @test same_name == integral(integral(H(v, v), v, (0, u)), u, (0, T))
    @test occursin("t_1", repr(MIME"text/plain"(), same_name))

    const_op = H(1, 1)
    @test simplify(integral(const_op, t, (1, 3))) == 2 * const_op
    @test simplify(integral(const_op, t, (3, 1))) == -2 * const_op
    time_weighted = integral(t * const_op, t, (0, T))
    @test simplify(time_weighted) == time_weighted
    zero_op = simplify(substitute(held, Dict(T => 0)))
    @test zero_op == simplify(0 * const_op)
    @test quantum_role(zero_op) === :operator
    @test domain(zero_op) == codomain(zero_op) == Set((space,))

    scalar = integral(t^2, t, (0, T))
    @test quantum_role(scalar) === :scalar
    @test simplify(scalar) == scalar
    @test simplify(integral(3, t, (1, 5))) === 12
    @test simplify(substitute(scalar, Dict(T => 0))) === 0

    other = HilbertSpace(:held_integral_other)
    transfer = ket(:destination, other) * bra(:source, space)
    mapped = integral(transfer * H(t, a), t, (0, T))
    @test domain(mapped) == Set((space,))
    @test codomain(mapped) == Set((other,))
    @test domain(mapped') == codomain(mapped)
    @test codomain(mapped') == domain(mapped)
    @test domain(mapped * H(a, a)) == domain(mapped)
end
