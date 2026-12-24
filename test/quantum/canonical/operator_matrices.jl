using LinearAlgebra: Diagonal, I, kron
using Symbolics: Symbolics, @variables

@testset "Ordered operator matrices on complete bases" begin
    @variables g
    H = HilbertSpace(:matrix_qubit; dimension=2)
    @algebra MatrixQubit H begin
        @operator X Z G Unknown
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
            @eigen G => g * n
        end
        @basis x(n ∈ 0:1) begin
            @eigen X => 1 - 2n
            @action Z => x(1 - n)
        end
        @overlaps z x sqrt(1 // 2) * [1 1; 1 -1]
    end
    (; X, Z, z, x) = MatrixQubit
    Mx, Mz = [0 1; 1 0], [1 0; 0 -1]
    @test operator_matrix(X, z) == Mx
    @test operator_matrix(Z, z) == Mz
    @test operator_matrix(X + Z, z) == Mx + Mz
    @test operator_matrix(X * Z, z) == Mx * Mz
    @test operator_matrix(Z * X, z) == Mz * Mx
    @test operator_matrix((X + im * Z)', z) == (Mx + im * Mz)'
    @test operator_matrix(Z, z; rows=[1, 0], cols=[0, 1]) == Mz[[2, 1], :]
    U = basis_change(z, x)
    exact_zero(M) = all(iszero, Symbolics.simplify.(M))
    @test exact_zero(operator_matrix(Z, z, x) - Mz * U)
    @test exact_zero(Mz * U - U * operator_matrix(Z, x))
    @test exact_zero(Mx * U - U * operator_matrix(X, x))

    symbolic = operator_matrix(MatrixQubit.G, z)
    @test isequal(symbolic[2, 2], g)
    @test symbolic[1, 1] == symbolic[1, 2] == symbolic[2, 1] == 0
    element = z(0)' * MatrixQubit.Unknown * z(1)
    scope = extend(Relations(), Equation(element, QExpr(3)))
    @test !(operator_matrix(MatrixQubit.Unknown, z)[1, 2] isa Number)
    @test operator_matrix(MatrixQubit.Unknown, z; relations=scope)[1, 2] == 3
    @test !(operator_matrix(MatrixQubit.Unknown, z)[1, 2] isa Number)

    @test_throws ArgumentError operator_matrix(z(0), z)
    @test_throws ArgumentError operator_matrix(Z, z; cols=[0, 0])
    @test operator_matrix(Z, z; rows=[0], cols=[0]) == reshape([1], 1, 1)
    @test_throws ArgumentError operator_matrix(Z, z; cols=[0, 2])
    @test_throws DimensionMismatch operator_matrix(Z, MatrixQubit(:unrelated_matrix_system).z)
    generic = StateFamily(:plain_matrix_states, H, 0:1)
    @test_throws ArgumentError operator_matrix(Z, generic)
    @test_throws ArgumentError operator_matrix(Z, generic; labels=[0])
    orthonormal = StateFamily(:orthonormal_matrix_states, H, 0:1; orthonormal=true)
    @test_throws ArgumentError operator_matrix(Z, orthonormal)
    @test operator_matrix(operator(identitymap(H)), orthonormal; labels=[0]) == reshape([1], 1, 1)

    q1, q2 = MatrixQubit(:matrix_left), MatrixQubit(:matrix_right)
    joint = q1.X * q2.Z
    forward = operator_matrix(joint, (q1.z, q2.z))
    reversed = operator_matrix(joint, (q2.z, q1.z))
    @test forward == kron(Mx, Mz)
    @test operator_matrix(q1.X, (q1.z, q2.z)) == kron(Mx, Matrix{Int}(I, 2, 2))
    shared = (1 // 3) * q1.X + (1 // 3) * q2.Z - (1 // 3) * joint
    grouped = collect_like_coefficients(shared)
    @test grouped == (1 // 3) * (q1.X + q2.Z - joint)
    @test domain(grouped) == codomain(grouped) == Set((q1.space, q2.space))
    @test operator_matrix(grouped, (q1.z, q2.z)) == operator_matrix(shared, (q1.z, q2.z))
    @test reversed == kron(Mz, Mx)
    @test reversed == forward[[1, 3, 2, 4], [1, 3, 2, 4]]
    @test operator_matrix(joint, (q1.z, q2.z); labels=([1, 0], 0:0)) == forward[[3, 1], [3, 1]]
    @test operator_matrix(joint, (q1.z, q2.z); labels=[(0, 1), (1, 1)]) == forward[[2, 4], [2, 4]]
    @test_throws DimensionMismatch operator_matrix(joint, (q1.z,))
    @test_throws DimensionMismatch operator_matrix(joint, (q1.z, q1.z))
end

@testset "Domain markers are ordinary labels in literal tuples" begin
    @algebra MarkerMatrix begin
        @operator A
        @basis state(k ∈ (:empty_range,)) begin
            @eigen A => 1
        end
    end
    @test operator_matrix(MarkerMatrix.A, MarkerMatrix.state) == reshape([1], 1, 1)
    @test operator_matrix(MarkerMatrix.A, MarkerMatrix.state; labels=(:empty_range,)) == reshape([1], 1, 1)
end

@testset "Charge compression retains explicit states and their boundaries" begin
    @algebra MatrixCharge begin
        @operator N
        @unitary S
        @basis charge(n ∈ ℤ) begin
            @eigen N => n
            @action S => charge(n + 1)
        end
    end
    (; S, N, charge) = MatrixCharge
    @variables n
    @test_throws ArgumentError operator_matrix(S, charge)
    @test_throws ArgumentError operator_matrix(S, charge; rows=-1:1)
    @test_throws ArgumentError operator_matrix(S, charge; cols=-1:1)
    @test_throws ArgumentError operator_matrix(S, charge; labels=-1:1, rows=-1:1)
    @test_throws ArgumentError operator_matrix(S, charge; labels=[1 // 2])
    @test_throws ArgumentError operator_matrix(S, charge; labels=[n])
    @test_throws ArgumentError operator_matrix(S, charge; labels=[0, 0])
    @test_throws ArgumentError operator_matrix(S, charge; labels=Iterators.countfrom(0))

    H = MatrixCharge.space
    D = dense_domain(H, VectorSpace(:restricted_matrix_domain, ComplexField()))
    R = operator(Map(:R, Hom(D, H)))
    requirement = Assumption(ket_vector(charge(0)), Membership(D))
    restricted_entry = only(operator_matrix(R, charge; labels=[0]))
    @test requirement in domain_conditions(restricted_entry)
    denied = extend(Relations(), Assumption(requirement.subject, Not(requirement.property)))
    @test_throws ArgumentError operator_matrix(R, charge; labels=[0], relations=denied)

    labels = -2:2
    T = operator_matrix(S, charge; labels)
    @test T isa Matrix
    @test T == [0 0 0 0 0; 1 0 0 0 0; 0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0]
    @test operator_matrix(N, charge; labels) == Diagonal(labels)
    @test operator_matrix(S' * S, charge; labels) == Matrix{Int}(I, 5, 5)
    @test T' * T == Diagonal([1, 1, 1, 1, 0])
    @test T * T' == Diagonal([0, 1, 1, 1, 1])
    @test simplify(S' * S * charge(2)) == charge(2)

    @test operator_matrix(S, charge; rows=[0, 1], cols=[-2, -1, 0]) == [0 1 0; 0 0 1]

    q1, q2 = MatrixCharge(:charge_left), MatrixCharge(:charge_right)
    coupled = q1.N * q2.N
    bases = (q1.charge, q2.charge)
    @test operator_matrix(coupled, bases; labels=(1:2, -1:1)) == Diagonal([-1, 0, 1, -2, 0, 2])
    @test operator_matrix(coupled, bases; labels=[(2, 1), (1, -1)]) == Diagonal([2, -1])
end

@testset "Finite selections from dependent and unresolved label domains" begin
    @variables j m upper
    @algebra AngularSelection begin
        @operator Jz J
        @basis jm(j ∈ HalfIntegers(0), m ∈ -j:1:j) begin
            @eigen Jz => m
            @eigen J => j
        end
    end
    (; Jz, J, jm) = AngularSelection
    @test_throws ArgumentError operator_matrix(Jz, jm)
    @test_throws ArgumentError operator_matrix(Jz, jm; labels=[(j, m)])
    @test_throws ArgumentError operator_matrix(Jz, jm; labels=[(1 // 2, 0)])
    @test_throws ArgumentError operator_matrix(Jz, jm; labels=(0:1, -1:1))
    half_spin = [(1 // 2, 1 // 2), (1 // 2, -1 // 2)]
    @test operator_matrix(Jz, jm; labels=half_spin) == Diagonal([1 // 2, -1 // 2])
    @test operator_matrix(10J + Jz, jm; labels=([2, 1], 0:1)) == Diagonal([20, 21, 10, 11])

    @algebra UnknownSize begin
        @operator N
        @basis state(n ∈ 0:upper) begin
            @eigen N => n
        end
    end
    @test_throws ArgumentError operator_matrix(UnknownSize.N, UnknownSize.state)
    @test_throws ArgumentError operator_matrix(UnknownSize.N, UnknownSize.state; rows=[0])

    @algebra WideSelection begin
        @operator N
        @basis level(n ∈ 0:10_000) begin
            @eigen N => n
        end
    end
    @test operator_matrix(WideSelection.N, WideSelection.level; labels=[10_000, 0]) == Diagonal([10_000, 0])
end
