using Symbolics: @variables

@testset "Declared mode exchange and local ladder laws" begin
    @variables i j θ
    unit(modes) = simplify(modes.a[1]^0)
    phase_modes = multiparticle(π/2, 2; name=:ordered_phase_modes, max_occupation=2)
    a, b = phase_modes.a[1], phase_modes.a[2]
    zero_op = simplify(0 * unit(phase_modes))
    for (x, y, q) in ((a, b', im), (b, a', -im), (a, b, -im), (b, a, im),
                      (a', b', -im), (b', a', im), (a', b, im), (b', a, -im))
        @test simplify(x * y - q * (y * x)) == zero_op
        @test simplify(q * (y * x) - x * y) == zero_op
        @test order_operators(x * y, (y, x)) == q * (y * x)
    end
    @test simplify(a * b') == a * b'
    @test simplify(a * b' + im * b' * a) != zero_op

    @test simplify(commutator(a, a')) == simplify(unit(phase_modes) - 3 * phase_modes.Pmax[1])
    @test simplify(commutator(a', a)) == simplify(-unit(phase_modes) + 3 * phase_modes.Pmax[1])
    @test simplify(a^3) == zero_op
    @test simplify(a' * a' * a') == zero_op
    @test simplify(a^2) != zero_op
    bracket = simplify(commutator(a, a'))
    for (occupation, coefficient) in ((0, 1), (1, 1), (2, -2))
        state = phase_modes.fock(1 => occupation, 2 => 1)
        @test simplify(bracket * state) == simplify(coefficient * state)
    end

    x, y = phase_modes.a[i], phase_modes.a[j]
    unknown = x * y' - im * y' * x
    @test simplify(unknown) == unknown
    @test order_operators(x * y', (y', x)) == x * y'
    @test simplify(commutator(x, y')) == commutator(x, y')
    ordered_sites = Relations(positive=(j-i,))
    @test simplify(unknown, ordered_sites) == zero_op
    @test order_operators(x * y', (y', x), ordered_sites) == im * y' * x

    symbolic = multiparticle(θ, 2; name=:symbolic_exchange_modes)
    c, d = symbolic.a[1], symbolic.a[2]
    swapped = order_operators(c * d', (d', c))
    @test swapped != c * d'
    @test simplify(c * d' - swapped) == simplify(0 * unit(symbolic))
    reverse_swapped = order_operators(d * c', (c', d))
    @test reverse_swapped != d * c'
    @test simplify(d * c' - reverse_swapped) == simplify(0 * unit(symbolic))
    held_phase = sum(_ -> reverse_swapped, :k, (1,))
    @test expand(substitute(held_phase, Dict(θ => π))) == -1 * c' * d
    for occupation in (1, 2)
        ket = symbolic.fock(1 => 1, 2 => occupation)
        @test simplify(d' * d * ket) == (occupation == 1 ? ket : occupation * ket)
    end

    hard = multiparticle(π, 2; name=:hard_core_exchange_modes, max_occupation=1)
    @test simplify(anticommutator(hard.a[i], hard.a[j]')) == delta(i, j) * unit(hard)
    @test simplify(hard.a[i]^2) == simplify(0 * unit(hard))
    @test order_operators(hard.a[1] * hard.a[2], (hard.a[2], hard.a[1])) ==
          -(hard.a[2] * hard.a[1])
    pseudo = multiparticle(π, 2; name=:unbounded_exchange_modes)
    @test simplify(commutator(pseudo.a[1], pseudo.a[1]')) == unit(pseudo)
    @test simplify(anticommutator(pseudo.a[1], pseudo.a[2]')) == simplify(0 * unit(pseudo))
    @test simplify(pseudo.a[1]^2) != simplify(0 * unit(pseudo))
    two_level = multiparticle(π/2, 2; name=:two_level_exchange_modes, max_occupation=1)
    @test simplify(anticommutator(two_level.a[1], two_level.a[1]')) == unit(two_level)
    separate = anticommutator(two_level.a[1], hard.a[1]')
    @test simplify(separate) == separate
    @test order_operators(two_level.a[1] * hard.a[1]', (hard.a[1]', two_level.a[1])) ==
          hard.a[1]' * two_level.a[1]

    empty = multiparticle(π/2, 2; name=:zero_cap_exchange_modes, max_occupation=0)
    @test simplify(empty.a[1]) == simplify(0 * unit(empty))
    @test simplify(empty.a[1]') == simplify(0 * unit(empty))
    @test simplify(commutator(empty.a[1], empty.a[1]')) == simplify(0 * unit(empty))
end
