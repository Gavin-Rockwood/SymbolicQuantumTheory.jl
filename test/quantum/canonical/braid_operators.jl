using Symbolics: @variables

@testset "Braid operator families and guarded words" begin
    chain = BraidOperators(:braid_chain, 4)
    B = chain.B
    unit = operator(identitymap(chain.space))
    zero_op = simplify(0 * unit)

    @test B[1] == B(1)
    @test B[3] == B(3)
    @test_throws ArgumentError B[0]
    @test_throws ArgumentError B[4]
    @test_throws ArgumentError B[3//2]
    @test_throws ArgumentError B[true]
    @test_throws ArgumentError B[1, 2]
    @test BraidOperators(:two_strands, 2).B[1] isa QExpr
    @test_throws ArgumentError BraidOperators(:one_strand, 1)
    @test_throws ArgumentError BraidOperators(:invalid_braid, true)
    @test_throws ArgumentError BraidOperators(:invalid_braid, 4//3)

    @test simplify(B[1]' * B[1]) == unit
    @test simplify(B[1] * B[1]') == unit
    @test simplify(B[1]^2) == B[1]^2
    for high in (B[3], B[3]'), low in (B[1], B[1]')
        @test simplify(high * low) == low * high
        @test simplify(commutator(high, low)) == zero_op
    end

    low_first = B[1] * B[2] * B[1]
    high_first = B[2] * B[1] * B[2]
    @test simplify(high_first) == low_first
    @test simplify(low_first - high_first) == zero_op
    @test simplify(high_first' - low_first') == zero_op
    @test simplify(B[2]' * B[1]' * B[2]') == B[1]' * B[2]' * B[1]'
    @test simplify(B[2] * B[1]' * B[2]) == B[2] * B[1]' * B[2]
    @test simplify(B[2] * B[1]) == B[2] * B[1]
    @test simplify(commutator(B[2], B[1])) != zero_op

    @variables i j
    descending = B[j] * B[i]
    swap = commutator(B[j], B[i]')
    @test simplify(descending) == descending
    @test simplify(swap) == swap
    separated = Relations(positive=(abs(i-j)-1,))
    @test simplify(swap, separated) == zero_op
    @test simplify(descending, separated) == descending
    oriented = Relations(positive=(j-i-1,))
    @test simplify(descending, oriented) == B[i] * B[j]
    neighboring = Relations(equations=(Equation(j, i+1),))
    @test simplify(B[j] * B[i] * B[j], neighboring) == B[i] * B[j] * B[i]
    @test simplify(B[j]' * B[i]' * B[j]', neighboring) == B[i]' * B[j]' * B[i]'
    @test simplify(descending) == descending
end

@testset "Braid sum domains and reused instances" begin
    @variables i n
    chain = BraidOperators(:braid_domain, 4)
    held = sum(chain.B[i], i)
    @test isempty(free_indices(held))
    @test expand(held) == chain.B[1] + chain.B[2] + chain.B[3]
    @test_throws ArgumentError substitute(chain.B[i], i => 4)

    formal = BraidOperators(:formal_braid_domain, n)
    formal_sum = sum(formal.B[i], i)
    @test free_indices(formal_sum) == Set((n,))
    @test expand(formal_sum) === formal_sum
    @test expand(substitute(formal_sum, Dict(n => 4))) == formal.B[1] + formal.B[2] + formal.B[3]
    @test_throws ArgumentError formal.B[0]
    @test_throws ArgumentError formal.B[n]
    @test_throws ArgumentError substitute(formal.B[i], i => n)

    copied = chain(:another_braid_domain)
    @test simplify(copied.B[3] * copied.B[1]) == copied.B[1] * copied.B[3]
    mixed = chain.B[3] * copied.B[1]
    @test simplify(mixed) == mixed
    @test domain(copied.B[1]) == Set((copied.space,))
    @test_throws ArgumentError chain(; strands=1)
    smaller = chain(; strands=3)
    @test_throws ArgumentError smaller.B[3]
    @test_throws ArgumentError chain.B[1] * smaller.B[1]
end
