using LinearAlgebra: I

@testset "Phase-weighted swaps as a braid representation" begin
    braids = BraidOperators(:representation_braids, 4)
    unitary_identity = braids.B[1]^0
    identity_matrix = Matrix{Complex{Int}}(I, 4, 4)
    swaps = map(1:3) do i
        permutation = collect(1:4)
        permutation[i], permutation[i+1] = permutation[i+1], permutation[i]
        identity_matrix[:, permutation]
    end
    plain_first, plain_second, plain_third = swaps
    first, second, third = im .* swaps

    @test simplify(braids.B[1]' * braids.B[1]) == unitary_identity
    @test first' * first == identity_matrix
    for invert_first in (false, true), invert_third in (false, true)
        low = invert_first ? braids.B[1]' : braids.B[1]
        high = invert_third ? braids.B[3]' : braids.B[3]
        low_matrix = invert_first ? first' : first
        high_matrix = invert_third ? third' : third
        @test simplify(high * low) == low * high
        @test high_matrix * low_matrix == low_matrix * high_matrix
    end

    @test simplify(braids.B[2] * braids.B[1] * braids.B[2]) ==
          braids.B[1] * braids.B[2] * braids.B[1]
    @test second * first * second == first * second * first
    @test simplify(braids.B[2]' * braids.B[1]' * braids.B[2]') ==
          braids.B[1]' * braids.B[2]' * braids.B[1]'
    @test second' * first' * second' == first' * second' * first'

    adjacent = braids.B[2] * braids.B[1]
    @test simplify(adjacent) == adjacent
    @test second * first != first * second
    squared = braids.B[1]^2
    @test simplify(squared) == squared
    @test simplify(squared) != unitary_identity
    @test plain_third * plain_first == plain_first * plain_third
    @test plain_second * plain_first * plain_second == plain_first * plain_second * plain_first
    @test plain_first^2 == identity_matrix
    @test first^2 == -identity_matrix
end
