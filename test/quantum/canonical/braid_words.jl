using Symbolics: @variables

@testset "Directed braid words and inverse cancellation" begin
    chain = BraidOperators(:directed_braid_words, 6)
    u, v, w = chain.B[1], chain.B[2], chain.B[4]
    identity_operator = u^0
    zero_operator = simplify(0 * identity_operator)

    @test simplify(u * u') == identity_operator
    @test simplify(u' * u) == identity_operator
    @test simplify(v * u * u') == v
    @test simplify(u * u' * v) == v
    @test simplify(v * u' * u * w) == v * w
    @test simplify(u^3 * (u')^3) == identity_operator
    @test simplify((u * v)' * (u * v)) == identity_operator
    @test simplify(u^2) != identity_operator
    @test simplify(u * v) == u * v
    @test simplify(v * u) == v * u
    @test simplify(v * u - u * v) != zero_operator
    @test order_operators(v * u, (u, v)) == v * u
    @test_throws ArgumentError simplify(u * u'; max_steps=0)

    for (higher, lower) in ((w, u), (w, u'), (w', u), (w', u'))
        @test simplify(higher * lower) == lower * higher
        @test simplify(higher * lower - lower * higher) == zero_operator
        @test order_operators(lower * higher, (higher, lower)) == higher * lower
    end
    @test simplify((w * u)^2) == u^2 * w^2
    @test simplify(v * u * v) == u * v * u
    @test simplify(v' * u' * v') == u' * v' * u'
    @test simplify(v * u * v * v') == v * u
    @test simplify(v' * u' * v' * v) == v' * u'
    @test simplify(v' * v * u * v) == u * v
    @test simplify(v * v' * u' * v') == u' * v'
    @test simplify(w * v * u * v * w') == u * v * u
    @test_throws ArgumentError simplify(v * u * v; max_steps=0)
end

@testset "Scoped index evidence in braid words" begin
    @variables i j
    chain = BraidOperators(:scoped_braid_words, 6)
    a, b = chain.B[i], chain.B[j]
    identity_operator = a^0
    held = b * a * b
    adjacent = Relations(equations=(Equation(j, i + 1),))
    @test simplify(held) == held
    @test simplify(held, adjacent) == a * b * a
    @test simplify(b' * a' * b', adjacent) == a' * b' * a'
    @test simplify(held) == held
    @test simplify(b * a, adjacent) == b * a

    distant = b * a'
    order = Relations(positive=(j - i - 1,))
    @test simplify(distant) == distant
    @test simplify(distant, order) == a' * b
    @test simplify(distant) == distant
    @test simplify(chain.B[i+2]' * a) == a * chain.B[i+2]'
    separated = Relations(positive=(abs(i-j) - 1,))
    @test simplify(commutator(b, a'), separated) == simplify(0 * identity_operator)
    @test order_operators(b * a', (a', b), separated) == a' * b

    same_site = Relations(equations=(Equation(j, i),))
    @test simplify(a * b') == a * b'
    @test simplify(a * b', same_site) == identity_operator
    @test simplify(a' * b, same_site) == identity_operator
    @test simplify(chain.B[2] * a * b', same_site) == chain.B[2]
    @test simplify(a' * b) == a' * b

    @algebra GenericIndexedUnitary begin
        @operator U(i) :unitary
        @operator V(i) :unitary
    end
    generic = GenericIndexedUnitary(:scoped_generic_unitary)
    @test simplify(generic.U(i) * generic.U(j)', same_site) == generic.U(i)^0
    distinct = generic.U(i) * generic.V(j)'
    @test simplify(distinct, same_site) == distinct
    independent = BraidOperators(:independent_braid_words, 6)
    crossed = a * independent.B[j]'
    @test simplify(crossed, same_site) == crossed
end
