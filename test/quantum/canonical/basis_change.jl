using LinearAlgebra: I
using Symbolics: Symbolics, Num, @variables

function exact_overlap_equal(left, right)
    difference = left - right
    return iszero(Symbolics.simplify(real(difference))) &&
           iszero(Symbolics.simplify(imag(difference)))
end

@testset "Complex overlaps and finite coordinate changes" begin
    H = HilbertSpace(:phase_qubit; dimension=2)
    @algebra PhaseQubit H begin
        @operator X Z
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
        end
        @basis y(n ∈ 0:1) begin
            @action Z => y(1 - n)
            @action X => (1 - 2n) * im * y(1 - n)
        end
        @basis x(n ∈ 0:1) begin
            @eigen X => 1 - 2n
            @action Z => x(1 - n)
        end
    end
    r = Num(Symbolics.term(sqrt, 1 // 2))
    U = r * [1 1; im -im]
    original_overlap = PhaseQubit.z(1)' * PhaseQubit.y(0)
    unresolved = simplify(original_overlap)
    @test !(unresolved isa Number)
    @test !(overlap_matrix(PhaseQubit.z, PhaseQubit.y)[2, 1] isa Number)
    @test_throws ArgumentError basis_change(PhaseQubit.z, PhaseQubit.y)
    alternate_phase = extend(Relations(), Equation(original_overlap, QExpr(-im * r)))
    @test exact_overlap_equal(simplify(original_overlap, alternate_phase), -im * r)

    table = copy(U)
    joined = with_overlaps(PhaseQubit, :z, :y, table)
    table[2, 1] = 0
    z, y = joined.z, joined.y
    @test joined !== PhaseQubit
    @test joined.space == H
    @test z(1) == PhaseQubit.z(1)
    @test_throws ArgumentError PhaseQubit.z(1)' * y(0)
    @test exact_overlap_equal(simplify(z(1)' * y(0)), im * r)
    @test exact_overlap_equal(simplify(y(0)' * z(1)), -im * r)
    @test exact_overlap_equal(interpret(y(0)' * z(1), joined), -im * r)
    @test isequal(simplify(original_overlap), unresolved)

    pairing = inner_product(H)
    @test exact_overlap_equal(evaluate(pairing, (ket_vector(z(1)), ket_vector(y(0))), joined.core), im * r)
    @test exact_overlap_equal(evaluate(pairing, (ket_vector(y(0)), ket_vector(z(1))), joined.core), -im * r)
    @test !(evaluate(pairing, (ket_vector(PhaseQubit.z(1)), ket_vector(PhaseQubit.y(0))),
                     PhaseQubit.core) isa Number)
    spectator = PhaseQubit(:overlap_spectator).z(0)
    @test exact_overlap_equal(simplify((z(1) * spectator)' * (y(0) * spectator)), im * r)
    @test exact_overlap_equal(simplify((y(0) * spectator)' * (z(1) * spectator)), -im * r)
    superposition = y(0) * spectator - 2 * spectator * y(1)
    @test exact_overlap_equal(simplify((spectator * z(1))' * superposition), 3im * r)
    @test exact_overlap_equal(simplify(superposition' * (z(1) * spectator)), -3im * r)
    @variables n
    @test !(simplify(z(n)' * y(0)) isa Number)

    @test all(exact_overlap_equal.(overlap_matrix(z, y), U))
    forward, reverse = basis_change(z, y), basis_change(y, z)
    @test all(exact_overlap_equal.(forward, U))
    @test all(exact_overlap_equal.(reverse, U'))
    @test all(exact_overlap_equal.(forward * reverse, Matrix{Int}(I, 2, 2)))
    @test all(exact_overlap_equal.(reverse * forward, Matrix{Int}(I, 2, 2)))
    coords = [0, 1]
    in_z = change_basis(coords, z, y)
    @test all(exact_overlap_equal.(in_z, U[:, 2]))
    @test all(exact_overlap_equal.(change_basis(in_z, y, z), coords))
    @test all(exact_overlap_equal.(basis_change(z, y; rows=[1, 0], cols=[1, 0]),
                                   U[[2, 1], [2, 1]]))
    @test basis_change(z, z; rows=[1, 0], cols=[0, 1]) == [0 1; 1 0]
    @test_throws ArgumentError basis_change(z, y; rows=[0, 0])
    @test_throws ArgumentError basis_change(z, y; cols=[0, 2])
    @test_throws ArgumentError basis_change(z, y; rows=[0])
    @test_throws DimensionMismatch basis_change(z, PhaseQubit(:other_basis).y)
    @test_throws DimensionMismatch change_basis([1], z, y)
    generic = StateFamily(:generic_levels, H, 0:1)
    orthonormal = StateFamily(:orthonormal_levels, H, 0:1; orthonormal=true)
    @test_throws ArgumentError basis_change(generic, generic)
    @test_throws ArgumentError basis_change(orthonormal, orthonormal)

    partial = with_overlaps(PhaseQubit, :z, :y, reshape([r], 1, 1); rows=[0], cols=[1])
    @test exact_overlap_equal(simplify(partial.z(0)' * partial.y(1)), r)
    @test exact_overlap_equal(only(overlap_matrix(partial.z, partial.y; rows=[0], cols=[1])), r)
    @test !(simplify(partial.z(1)' * partial.y(0)) isa Number)
    @test !(overlap_matrix(partial.z, partial.y)[2, 1] isa Number)
    @test_throws ArgumentError basis_change(partial.z, partial.y)
    @test_throws ArgumentError with_overlaps(PhaseQubit, :z, :y, reshape([2], 1, 1); rows=[0], cols=[1])
    callback = with_overlaps(PhaseQubit, :z, :y, (i, j) -> i == 0 ? r : (1 - 2j) * im * r)
    @test all(exact_overlap_equal.(basis_change(callback.z, callback.y), U))
    reordered = with_overlaps(PhaseQubit, :z, :y, U[[2, 1], [2, 1]]; rows=[1, 0], cols=[1, 0])
    @test all(exact_overlap_equal.(basis_change(reordered.z, reordered.y), U))
    rebuilt = joined(:rebuilt_phase_qubit)
    @test rebuilt.space != H
    @test exact_overlap_equal(simplify(rebuilt.y(0)' * rebuilt.z(1)), -im * r)
    @test all(exact_overlap_equal.(basis_change(rebuilt.z, rebuilt.y), U))

    @test_throws DimensionMismatch with_overlaps(PhaseQubit, :z, :y, [1 0])
    @test_throws ArgumentError with_overlaps(PhaseQubit, :z, :y, [1 0; 0 0])
    @test_throws ArgumentError with_overlaps(PhaseQubit, :z, :y, sqrt(0.5) * [1 1; im -im])
    @test_throws ArgumentError with_overlaps(PhaseQubit, :z, :x, [1 0; 0 1])
    @test_throws ArgumentError with_overlaps(joined, :y, :z, U)
end

@testset "Overlap declarations inside an algebra" begin
    @algebra DeclaredOverlap HilbertSpace(:nested_overlap; dimension=2) begin
        @basis z(n ∈ 0:1) begin end
        @basis y(n ∈ 0:1) begin end
        @overlaps z y sqrt(1 // 2) * [1 1; im -im]
    end
    r = Num(Symbolics.term(sqrt, 1 // 2))
    @test exact_overlap_equal(simplify(DeclaredOverlap.z(1)' * DeclaredOverlap.y(0)), im * r)
    @test exact_overlap_equal(simplify(DeclaredOverlap.y(0)' * DeclaredOverlap.z(1)), -im * r)
    @test all(exact_overlap_equal.(basis_change(DeclaredOverlap.z, DeclaredOverlap.y), r * [1 1; im -im]))
end

@testset "Partial selections in finite representations" begin
    @algebra Selection HilbertSpace(:finite_selection; dimension=2) begin
        @operator Z
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
        end
    end
    (; z, Z) = Selection
    selected = [1]
    @test only(overlap_matrix(z, z; rows=selected, cols=selected)) == 1
    @test only(operator_matrix(Z, z; labels=selected)) == -1
    @test_throws ArgumentError basis_change(z, z; rows=selected, cols=selected)
    projection = resolution(z; labels=selected, trace=true)
    @test projection.kind === :projector
    @test projection.expression == z(1) * z(1)'

    @test size(overlap_matrix(z, z; rows=[], cols=selected)) == (0, 1)
    @test size(operator_matrix(Z, z; rows=selected, cols=[])) == (1, 0)
end
