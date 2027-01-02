using Test
using SparseArrays: issparse, sparse, spzeros

@testset "CSS binary check matrices" begin
    x_checks = sparse([1 1 0; 0 1 1; 1 0 1; 1 1 0])
    z_checks = Bool[1 1 1; 1 1 1]
    code = CSSCode(x_checks, z_checks)
    @test issparse(code.x_checks) && issparse(code.z_checks)
    @test eltype(code.x_checks) === eltype(code.z_checks) === Bool
    @test (code.x_rank, code.z_rank) == (2, 1)
    @test logical_qubits(code) == 0

    # Both error masks at the same qubit describe Y.
    @test syndrome(code, (1, 0, 0), (true, false, false)) ==
          (; x_checks=Bool[1, 0, 1, 1], z_checks=Bool[1, 1])
    @test syndrome(code, [0, 0, 0], [1, 1, 1]) ==
          (; x_checks=falses(4), z_checks=falses(2))
    x_checks[1, 1] = 0
    public_copy = code.z_checks
    public_copy[1, 1] = false
    @test code.x_checks[1, 1] && code.z_checks[1, 1]

    empty_checks = CSSCode(spzeros(Bool, 0, 3), falses(0, 3))
    @test size(empty_checks.x_checks) == size(empty_checks.z_checks) == (0, 3)
    @test logical_qubits(empty_checks) == 3
    @test syndrome(empty_checks, [1, 0, 1], falses(3)) ==
          (; x_checks=falses(0), z_checks=falses(0))
    one_family = CSSCode([1 1 0], spzeros(Bool, 0, 3))
    @test logical_qubits(one_family) == 2
    @test syndrome(one_family, falses(3), (0, 1, 0)) ==
          (; x_checks=trues(1), z_checks=falses(0))
    no_qubits = CSSCode(falses(3, 0), falses(1, 0))
    @test syndrome(no_qubits, (), ()) == (; x_checks=falses(3), z_checks=falses(1))
    @test logical_qubits(no_qubits) == 0

    @test_throws ArgumentError CSSCode([1 0], [1 1])
    @test_throws ArgumentError CSSCode([2 0], falses(0, 2))
    @test_throws ArgumentError CSSCode(falses(0, 2), sparse([-1 1]))
    @test_throws DimensionMismatch CSSCode(falses(0, 2), falses(0, 3))
    @test_throws DimensionMismatch syndrome(code, falses(2), falses(3))
    @test_throws DimensionMismatch syndrome(code, falses(3), falses(2))
    @test_throws ArgumentError syndrome(code, (0, 0, 2), falses(3))
    @test_throws ArgumentError syndrome(code, falses(3), (0, -1, 0))
end
