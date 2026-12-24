using Symbolics: @variables

@testset "Two fermion modes on one occupation space" begin
    f = FermionModes(:fermion_modes, Lattice(2))
    labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
    @test f.vacuum == f.fock()
    @test f.fock(2 => 1; default=0) == f.fock(2 => 1)
    @test f.fock(; default=1) == f.fock(1 => 1, 2 => 1)
    @test simplify(f.c(1)' * f.c(2)' * f.vacuum) == f.fock(1 => 1, 2 => 1)
    @test simplify(f.c(2)' * f.c(1)' * f.vacuum) == -f.fock(1 => 1, 2 => 1)
    @test simplify(f.c(1)' * f.c(1)' * f.vacuum) == simplify(0 * f.vacuum)
    @test simplify(f.c(2) * f.fock(1 => 1, 2 => 1)) == -f.fock(1 => 1)
    @test domain(f.c(1)) == domain(f.c(2)) == codomain(f.vacuum)
    @test simplify(anticommutator(f.c(1), f.c(1)')) == f.c(1)^0
    @test simplify(anticommutator(f.c(1), f.c(2)')) == simplify(0 * f.c(1)^0)

    for occupation in labels
        state = f.fock((site => n for (site, n) in enumerate(occupation) if n != 0)...)
        zero_state = simplify(0 * state)
        for i in 1:2
            @test simplify(state' * f.N(i) * state) == occupation[i]
            @test simplify(f.c(i) * f.vacuum) == simplify(0 * f.vacuum)
            for j in 1:2
                @test simplify(anticommutator(f.c(i), f.c(j)') * state) ==
                      (i == j ? state : zero_state)
                @test simplify(anticommutator(f.c(i), f.c(j)) * state) == zero_state
            end
        end
    end

    # In the chosen label order, c₂ picks up a minus sign on |1,1⟩.
    c1 = [0 0 1 0; 0 0 0 1; 0 0 0 0; 0 0 0 0]
    c2 = [0 1 0 0; 0 0 0 0; 0 0 0 -1; 0 0 0 0]
    @test operator_matrix(f.c(2), f.fock) == c2
    for (i, reference) in enumerate((c1, c2))
        @test operator_matrix(f.c(i), f.fock; labels) == reference
        @test operator_matrix(f.c(i)', f.fock; labels) == reference'
        @test operator_matrix(f.N(i), f.fock; labels) == reference' * reference
    end

    repeated = FermionModes(:fermion_modes, 2)
    other = f(:other_fermion_modes)
    @test repeated.fock(1 => 1) == f.fock(1 => 1)
    @test hash(repeated.fock(1 => 1)) == hash(f.fock(1 => 1))
    @test other.fock(1 => 1) != f.fock(1 => 1)
    @test other.c(1) * f.c(2) == f.c(2) * other.c(1)

    @test_throws ArgumentError f.c(0)
    @test_throws ArgumentError f.N(3)
    @test_throws ArgumentError f.c(1.5)
    @test_throws ArgumentError f.fock(1 => 2)
    @test_throws ArgumentError f.fock(1)
    @test_throws MethodError f.fock(i=1)
end

@testset "Exact boson occupation actions without a cutoff" begin
    b = BosonModes(:boson_modes, Lattice(2))
    @test b.vacuum == b.fock()
    @test b.fock(2 => 3; default=5) == b.fock(1 => 5, 2 => 3)
    @test simplify(commutator(b.a(2), b.a(2)')) == b.a(2)^0
    @test simplify(commutator(b.a(1), b.a(2)')) == simplify(0 * b.a(1)^0)
    @test simplify(b.a(1) * b.vacuum) == simplify(0 * b.vacuum)
    @test simplify(b.a(2)' * b.a(1)' * b.vacuum) == b.fock(1 => 1, 2 => 1)
    @test simplify(b.a(1)' * b.a(2)' * b.vacuum) == b.fock(1 => 1, 2 => 1)

    large = b.fock(1 => 10_000, 2 => 3)
    @test simplify(b.a(1) * large) == 100 * b.fock(1 => 9_999, 2 => 3)
    @test simplify(b.a(1)' * b.fock(1 => 9_999, 2 => 3)) == 100 * large
    @test simplify(b.a(2)' * large) == 2 * b.fock(1 => 10_000, 2 => 4)
    @test simplify(b.N(1) * large) == 10_000 * large
    @test simplify(commutator(b.a(1), b.a(1)') * large) == large
    @test simplify(commutator(b.a(1), b.a(2)') * large) == simplify(0 * large)

    @test_throws ArgumentError b.a(3)
    @test_throws ArgumentError b.fock(1 => -1)
    @test_throws ArgumentError b.fock(1 => 1 // 2)
    @test_throws ArgumentError b.fock(3 => 1)
end

@testset "Hopping follows the lattice bonds" begin
    chain = Lattice(3)
    open = FermionModes(:open_chain, chain)
    H = -2 * sum(open.c(i)' * open.c(j) + open.c(j)' * open.c(i) for (i, j) in bonds(chain))
    labels = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    @test operator_matrix(H, open.fock; labels) == [0 -2 0; -2 0 -2; 0 -2 0]
    @test simplify(H * open.fock(2 => 1)) ==
          (-2) * open.fock(1 => 1) + (-2) * open.fock(3 => 1)
    @test simplify(open.vacuum' * H * open.vacuum) == 0
end

@testset "Indexed canonical relations without a specified site set" begin
    f = FermionModes(:formal_fermions)
    b = BosonModes(:formal_bosons)
    @variables i j
    fermion_identity = f.c(i)^0
    boson_identity = b.a(i)^0

    fermion_delta = simplify(anticommutator(f.c(i), f.c(j)'))
    boson_delta = simplify(commutator(b.a(i), b.a(j)'))
    @test fermion_delta == delta(i, j) * fermion_identity
    @test boson_delta == delta(i, j) * boson_identity
    @test free_indices(fermion_delta) == free_indices(boson_delta) == Set((i, j))
    @test simplify(anticommutator(f.c(j)', f.c(i))) == fermion_delta
    @test simplify(commutator(b.a(j)', b.a(i))) == (-delta(i, j)) * boson_identity
    @test simplify(anticommutator(f.c(i), f.c(i)')) == fermion_identity
    @test simplify(commutator(b.a(i), b.a(i)')) == boson_identity
    @test simplify(anticommutator(f.c(1), f.c(2)')) == simplify(0 * fermion_identity)
    @test simplify(commutator(b.a(1), b.a(2)')) == simplify(0 * boson_identity)
    @test simplify(anticommutator(f.c(i), f.c(j))) == simplify(0 * fermion_identity)
    @test simplify(commutator(b.a(i)', b.a(j)')) == simplify(0 * boson_identity)
    @test simplify(f.c(i) * f.c(i)) == simplify(0 * fermion_identity)
    @test free_indices(b.N(i)) == Set((i,))

    @test f.fock() == f.vacuum
    @test f.fock(1 => 1, 3 => 1) == f.fock(3 => 1, 1 => 1; default=0)
    @test f.fock(3 => 1) == f.fock(1 => 0, 3 => 1)
    @test b.fock(2 => 3) == b.fock(1 => 0, 2 => 3)
    @test_throws ArgumentError f.fock(1 => 1, 1 => 0)
    @test_throws ArgumentError f.fock(i => 1, i => 1)
    @test_throws ArgumentError f.fock(0 => 1)
    @test_throws ArgumentError f.fock(2 => 2)
    @test_throws ArgumentError f.fock(; default=2)
    @test_throws ArgumentError b.fock(2 => -1)
    @test_throws ArgumentError b.fock(2 => 1 // 2)
    @test_throws ArgumentError FermionModes(:finite_modes, 2).fock(3 => 1)
    background = b.fock(i => 1, j => 2; default=5)
    @test free_indices(background) == Set((i, j))
    @test substitute(background, Dict(i => 1, j => 2)) == b.fock(1 => 1, 2 => 2; default=5)
    @test_throws ArgumentError substitute(background, Dict(i => 1, j => 1))
    single_override = b.fock(i => 2; default=5)
    @test simplify(b.N(i) * single_override) == 2 * single_override
    concrete_background = b.fock(2 => 3; default=5)
    @test simplify(b.N(1) * concrete_background) == 5 * concrete_background
    @test simplify(b.N(2) * concrete_background) == 3 * concrete_background
    @test simplify(f.c(i) * f.vacuum) == simplify(0 * f.vacuum)
    @test simplify(f.N(i) * f.vacuum) == simplify(0 * f.vacuum)
    @test simplify(f.c(4)' * f.fock(1 => 1)) == -f.fock(1 => 1, 4 => 1)
    @test simplify(b.a(4)' * b.vacuum) == b.fock(4 => 1)
    symbolic_occupation = f.c(i)' * f.vacuum
    @test simplify(symbolic_occupation) == f.fock(i => 1)
    @test free_indices(symbolic_occupation) == Set((i,))
    symbolic_boson = b.a(i)' * b.vacuum
    @test simplify(symbolic_boson) == b.fock(i => 1)
    @test free_indices(symbolic_boson) == Set((i,))

    @test simplify(f.vacuum' * f.c(i) * f.c(j)' * f.vacuum) == delta(i, j)
    @test simplify(b.vacuum' * b.a(i) * b.a(j)' * b.vacuum) == delta(i, j)
    @test_throws ArgumentError operator_matrix(f.c(1), f.fock)
    @test_throws ArgumentError operator_matrix(b.a(1), b.fock)
    @test operator_matrix(f.c(1), f.fock; labels=[(0,), (1,)]) == [0 1; 0 0]

    unrelated = operator(:unrelated_mode_operator, f.space)
    unsupported = anticommutator(f.c(i), unrelated)
    @test simplify(unsupported) == unsupported
end

@testset "Sums over inferred mode sites" begin
    @variables i j
    f = FermionModes(:indexed_sum, 2)
    b = BosonModes(:indexed_boson_sum, 2)
    @test f.c[i] == f.c(i)
    @test f.N[i] == f.N(i)
    @test b.a[2] == b.a(2)
    @test_throws ArgumentError f.c[3]

    number = sum(f.N[i], i)
    @test isempty(free_indices(number))
    @test operator_matrix(expand(number), f.fock) == [0 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 2]
    total = sum(f.c[i]' * f.c[j], (i, j))
    @test isempty(free_indices(total))
    @test operator_matrix(expand(total), f.fock; labels=[(1, 0), (0, 1)]) == [1 1; 1 1]

    formal = FermionModes(:unbounded_site_sum)
    pair_sum = sum(formal.c[i]' * formal.c[j], (i, j))
    @test isempty(free_indices(pair_sum))
    @test expand(pair_sum) === pair_sum
    @test occursin(raw"\sum\limits_{i,j}", repr(MIME"text/latex"(), pair_sum))
    @test free_indices(sum(formal.c[i]' * formal.c[j], i)) == Set((j,))
    @test_throws ArgumentError sum(operator(:unrelated, f.space), i)
    @test_throws ArgumentError sum(f.N[i], (i, j))
    @test_throws ArgumentError sum(f.c[i]' * b.a[j], (i, j))
    @test !isempty(expand(sum(f.c[i]' * b.a[j], (i, j), (1:2, 1:2))).arguments)
end

@testset "Symbolic mode counts are formal upper bounds" begin
    @variables L i
    f = FermionModes(:symbolic_site_fermions, L)
    b = BosonModes(:symbolic_site_bosons, L)
    @test !satisfies(f.space, FiniteDimensional(ComplexField()))
    @test !satisfies(b.space, FiniteDimensional(ComplexField()))
    @test simplify(f.c(3)' * f.vacuum) == f.fock(3 => 1)
    @test simplify(b.a(2) * b.fock(2 => 4)) == 2 * b.fock(2 => 3)

    for modes in (f, b)
        @test modes.N[L] == modes.N(L)
        @test_throws ArgumentError modes.N[L+1]
        @test_throws ArgumentError modes.fock(L+1 => 1)
        @test_throws ArgumentError modes.N[0]
        @test_throws ArgumentError modes.N[3//2]
        @test_throws ArgumentError operator_matrix(modes.N[1], modes.fock)
        @test operator_matrix(modes.N[1], modes.fock; labels=[(0,0), (1,0)]) == [0 0; 0 1]

        number = sum(modes.N[i], i)
        @test free_indices(number) == Set((L,))
        @test expand(number) === number
        @test expand(substitute(number, Dict(L => 2))) == modes.N[1] + modes.N[2]
        @test_throws ArgumentError substitute(number, Dict(L => 0))
        @test_throws ArgumentError substitute(number, Dict(L => -1))
        @test_throws ArgumentError substitute(number, Dict(L => 3//2))
        @test expand(number) === number
    end

    @test_throws ArgumentError FermionModes(:invalid_count, 0)
    @test_throws ArgumentError BosonModes(:invalid_count, 3//2)
end
