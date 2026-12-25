using OrderedCollections: OrderedDict
using LinearAlgebra: Diagonal, I
using Symbolics: Symbolics, @variables

@testset "Sparse block perturbation and resolved branches" begin
    sqt = SymbolicQuantumTheory
    status(x) = iszero(x) ? :zero : :nonzero
    divide(x, gap) = gap isa Union{Integer,Rational} ? x * inv(gap // 1) : x / gap
    clean(x) = sqt.reduce_exact_scalar(x)
    function solve(E, Vs, seeds, degree; limit=4096, classify=status, assume=false)
        calls = Dict{Tuple{Int,Int},Int}()
        function action(j, key)
            calls[(j,key)] = get(calls, (j,key), 0) + 1
            return OrderedDict{Int,Number}(i => Vs[j][i,key] for i in eachindex(E)
                                            if !iszero(Vs[j][i,key]))
        end
        block = sqt.perturbation_block(seeds, degree, length(Vs), i -> E[i],
                                      action, classify, divide, clean, limit; assume)
        @test all(isone, values(calls))
        branches = sqt.perturbation_branches(block, classify, divide, clean, limit; assume)
        return block, branches
    end

    function check_series(E, Vs, block, solution)
        n = length(E)
        H = (Diagonal(E), Vs...)
        vector(col) = ComplexF64[numerical(get(col, k, 0)) for k in 1:n]
        K = [ComplexF64.(numerical.(A)) for A in block.matrices]
        D = [hcat(vector.(columns)...) for columns in block.columns]
        for j in 0:block.block_order
            @test K[j+1] ≈ K[j+1]' atol=1e-11
            @test sum(D[k+1]' * D[j-k+1] for k in 0:j) ≈
                (j == 0 ? Matrix(I, length(block.keys), length(block.keys)) : zero(K[1])) atol=1e-11
            @test sum(H[k+1] * D[j-k+1] for k in 0:min(j,length(Vs))) ≈
                sum(D[k+1] * K[j-k+1] for k in 0:j) atol=1e-11
        end
        for branch in solution.branches
            ψ = vector.(branch.state_coefficients)
            energy = numerical.(branch.energy_coefficients)
            for j in 0:branch.state_order
                @test sum(H[k+1] * ψ[j-k+1] for k in 0:min(j,length(Vs))) ≈
                    sum(energy[k+1] * ψ[j-k+1] for k in 0:j) atol=1e-11
                @test sum(ψ[k+1]' * ψ[j-k+1] for k in 0:j) ≈ (j == 0) atol=1e-11
                @test imag(ψ[1]' * ψ[j+1]) ≈ 0 atol=1e-11
            end
        end
    end

    @testset "Virtual partner discovered at second order" begin
        E = [0, 4, 0]
        V = [0 1 0; 1 0 1; 0 1 0]
        block, solution = solve(E, (V,), [1], 3)
        @test block.keys == [1,3]
        @test block.matrices[3] == fill(-1//4, 2, 2)
        @test sort([b.energy_coefficients[3] for b in solution.branches]) == [-1//2, 0]
        @test all(b -> b.state_order == 1 && b.next_order == 4, solution.branches)
        check_series(E, (V,), block, solution)
        explicit, _ = solve(E, (V,), [1,3], 3)
        @test explicit.columns == block.columns
        @test explicit.matrices == block.matrices
        partial, _ = solve(E, (V,), [1], 2; limit=2)
        @test partial.discovery == :incomplete && partial.block_order == 1
        @test only(partial.conditions).reason == :max_terms

        # Paths with opposite signs must cancel before deciding on a resonance.
        destructive = [0 1 1 0; 1 0 0 1; 1 0 0 -1; 0 1 -1 0]
        cancelled, _ = solve([0, 2, 2, 0], (destructive,), [1], 2)
        @test cancelled.keys == [1] && cancelled.block_order == 2
    end

    @testset "Unequal retained energies and complex phases" begin
        E = [0, 3, 5]
        V = [1 im 2; -im 0 1; 2 1 0]
        block, solution = solve(E, (V,), [1,2], 4)
        check_series(E, (V,), block, solution)
        @test block.matrices[3][1,2] == -7//10
        reversed, other = solve(E, (V,), [2,1], 4)
        @test all(reverse(A, dims=(1,2)) == B for (A,B) in zip(block.matrices,reversed.matrices))
        @test solution.branches[1].energy_coefficients == other.branches[2].energy_coefficients
    end

    @testset "Splittings, repeated eigenspaces and delayed mixing" begin
        X, Y, Z = [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1]
        E = [0, 0]
        block, complex_pair = solve(E, (Y,), [1], 2)
        check_series(E, (Y,), block, complex_pair)
        @test length(complex_pair.branches) == 2
        @test sort([b.energy_coefficients[2] for b in complex_pair.branches]) == [-1,1]
        tilted = [3 4im; -4im -3]
        block, rotated = solve(E, (tilted, X), [1], 3)
        @test sort([b.energy_coefficients[2] for b in rotated.branches]) == [-5, 5]
        check_series(E, (tilted, X), block, rotated)

        series = (zero(X), Z, X)
        _, early = solve(E, series, [1,2], 2)
        @test all(b -> b.state_order == 0 && b.next_order == 3, early.branches)
        block, mixed = solve(E, series, [1,2], 3)
        @test mixed.branches[1].state_coefficients[2][2] == 1//2
        check_series(E, series, block, mixed)

        # The separated third level mediates a later split in the doublet.
        ops = (Diagonal([1,1,3]), [0 0 2; 0 0 0; 2 0 0])
        _, repeated = solve(zeros(Int,3), ops, [1,2,3], 2)
        @test only(repeated.unresolved).energy_coefficients == [0,1,0]
        @test only(repeated.unresolved).multiplicity == 2
        @test length(repeated.branches) == 1
        block, split = solve(zeros(Int,3), ops, [1,2,3], 3)
        @test sort([b.energy_coefficients[4] for b in split.branches]) == [-2,0,2]
        check_series(zeros(Int,3), ops, block, split)
    end

    @testset "Exact triplets" begin
        E = zeros(Int, 3)
        V = ones(Int, 3, 3)
        block, exact = solve(E, (V,), [1], 1)
        @test only(exact.branches).energy_coefficients == [0, 3]
        @test only(exact.unresolved).multiplicity == 2
        @test only(exact.unresolved).energy_coefficients == [0,0]
        check_series(E, (V,), block, exact)
        reducible = [0 0 1; 0 3 0; 1 0 0]
        _, exact = solve(E, (reducible,), [1,2,3], 1)
        @test all(b -> b.energy_coefficients[2] isa Integer, exact.branches)
        @test sort([b.energy_coefficients[2] for b in exact.branches]) == [-1,1,3]
        connected = [0 1 2; 1 3 4; 2 4 5]
        block, held = solve(E, (connected,), [1], 2)
        @test isempty(held.branches)
        sector = only(held.unresolved)
        @test sector.reason === :unresolved_splitting && sector.multiplicity == 3
        @test first(sector.matrices) == block.matrices[2] == connected
        _, rounded = solve(E, (float.(V),), [1], 1)
        @test only(rounded.unresolved).reason === :unresolved_splitting
        @test isempty(rounded.branches)
    end

    @testset "Unknown gaps preserve lower orders" begin
        @variables Δ
        classify(x) = iszero(x) ? :zero : :unknown
        blocked, _ = solve([0, Δ], ([0 1; 1 0],), [1], 2; classify)
        @test blocked.block_order == 0
        @test only(blocked.conditions).reason === :unknown_gap
        @test isequal(only(blocked.conditions).gap, -Δ)
        joint, unresolved = solve([0, Δ], ([0 1; 1 0],), [1,2], 2; classify)
        @test joint.block_order == 2
        @test isempty(unresolved.branches)
        @test only(unresolved.unresolved).reason === :unresolved_splitting
    end

    # Only literal numbers are decidable, as for unconstrained symbols.
    undecided(x) = iszero(x) ? :zero :
        x isa Union{Integer,Rational,Complex{<:Union{Integer,Rational}}} ? :nonzero : :unknown

    function substituted(block, solution, values)
        value(x) = sqt.reduce_exact_scalar(x isa Complex ?
            complex(value(real(x)), value(imag(x))) : Symbolics.substitute(x, values))
        column(c) = OrderedDict{Int,Number}(k => value(v) for (k,v) in c)
        columns = [map(column, layer) for layer in block.columns]
        matrices = [map(value, A) for A in block.matrices]
        branches = map(solution.branches) do b
            (; b.state_order, state_coefficients=map(column, b.state_coefficients),
               energy_coefficients=map(value, b.energy_coefficients))
        end
        return (; block..., columns, matrices), (; solution..., branches)
    end

    @testset "Every unknown gap of a degree is reported" begin
        @variables a b
        V = [0 1 1; 1 0 0; 1 0 0]
        block, solution = solve([0, a, b], (V,), [1], 3; classify=undecided)
        @test block.block_order == 0 && block.discovery === :incomplete
        @test [(c.reason, c.seed, c.target, c.degree) for c in block.conditions] ==
            [(:unknown_gap, 1, 2, 1), (:unknown_gap, 1, 3, 1)]
        @test all(isequal.([c.gap for c in block.conditions], [-a, -b]))
        @test isempty(block.assumptions) && isempty(solution.assumptions)
    end

    @testset "Assumed gaps agree with a dense numeric check" begin
        @variables a b c
        E = [0, a, b, c]
        V = [1 1 2im 0; 1 0 1 1; -2im 1 -1 1; 0 1 1 2]
        block, solution = solve(E, (V,), [1], 4; classify=undecided, assume=true)
        @test block.block_order == 4 && isempty(block.conditions)
        @test [(x.kind, x.seed, x.target, x.degree) for x in block.assumptions] ==
            [(:gap, 1, 2, 1), (:gap, 1, 3, 1), (:gap, 1, 4, 2)]
        @test all(isequal.([x.gap for x in block.assumptions], [-a, -b, -c]))
        values = Dict(a => 3//1, b => 5//1, c => -7//2)
        concrete, resolved = substituted(block, solution, values)
        dense = [0//1, 3//1, 5//1, -7//2]
        check_series(dense, (V,), concrete, resolved)
        reference, _ = solve(dense, (V,), [1], 4)
        @test concrete.matrices == reference.matrices
    end

    @testset "Assumptions belong to the final block" begin
        @variables Δ Γ
        # Level 3 is external to seed 1 at first order, then resonant with seed 2 at second order.
        V = [0 0 1 1 0; 0 0 0 0 1; 1 0 0 0 1; 1 0 0 0 0; 0 1 1 0 0]
        block, _ = solve([Δ, 0, 0, Γ, 1], (V,), [1,2], 2; classify=undecided, assume=true)
        @test block.keys == [1,2,3]
        @test all(x -> x.target != 3, block.assumptions)
        @test count(x -> (x.seed, x.target) == (1, 4), block.assumptions) == 1
        @test allunique([(x.seed, x.target) for x in block.assumptions])
        first_order, _ = solve([Δ, 0, 0, Γ, 1], (V,), [1,2], 1; classify=undecided, assume=true)
        @test any(x -> x.target == 3, first_order.assumptions)

        resonant, _ = solve([0, Δ, 0], ([0 1 0; 1 0 1; 0 1 0],), [1], 3;
                            classify=undecided, assume=true)
        @test resonant.keys == [1,3]
        @test all(x -> x.target == 2, resonant.assumptions)
    end

    @testset "Assumed exchanges and splittings" begin
        @variables g h
        exchange = [0 g; g 0]
        _, held = solve([0, 0], (exchange,), [1], 2; classify=undecided)
        @test isempty(held.branches) && isempty(held.assumptions)
        @test only(held.unresolved).reason === :unresolved_splitting
        block, solution = solve([0, 0], (exchange,), [1], 2; classify=undecided, assume=true)
        @test length(solution.branches) == 2
        assumed = only(solution.assumptions)
        @test assumed.kind === :exchange && isequal(assumed.gap, g)
        concrete, resolved = substituted(block, solution, Dict(g => 3//1))
        check_series([0, 0], ([0 3; 3 0],), concrete, resolved)

        both = [0 g-im*h; g+im*h 0]
        _, solution = solve([0, 0], (both,), [1,2], 1; classify=undecided, assume=true)
        assumed = only(solution.assumptions)
        @test assumed.kind === :exchange && iszero(clean(assumed.gap - g^2 - h^2))

        diagonal = [g 0; 0 h]
        _, held = solve([0, 0], (diagonal,), [1,2], 2; classify=undecided)
        @test isempty(held.branches) && isempty(held.assumptions)
        @test only(held.unresolved).reason === :unresolved_splitting
        _, solution = solve([0, 0], (diagonal,), [1,2], 2; classify=undecided, assume=true)
        @test length(solution.branches) == 2
        assumed = only(solution.assumptions)
        @test assumed.kind === :splitting && isequal(assumed.gap, clean(h - g))
    end
end
