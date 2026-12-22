using LinearAlgebra: kron, I
using Symbolics: @variables
import Symbolics
import SymbolicQuantumTheory as SQT

@testset "Canonical frame transformations" begin
    @algebra FrameQubit HilbertSpace(:frame_qubit; dimension=2) begin
        @unitary X Z
        @operator Unknown
        @basis z(n ∈ 0:1) begin
            @action X => z(1-n)
            @eigen Z => 1-2n
        end
    end
    (; X, Z, z, Unknown) = FrameQubit
    mx, mz = [0 1; 1 0], [1 0; 0 -1]
    @test operator_matrix(transform(X, Z), z) == mz' * mx * mz
    @test operator_matrix(frame_transform(X, Z), z) == -mx
    @test operator_matrix(frame_transform(X, Z; derivative=-im * Z * Z, hbar=2), z) ==
        mz' * mx * mz - 2mz
    @test_throws ArgumentError transform(X, Unknown)
    @test_throws ArgumentError transform(z(0), Z)
    @test_throws ArgumentError frame_transform(X, Z; derivative=Z)
    @test_throws ArgumentError frame_transform(X, Z; derivative=-im * Z, hbar=im)
    facts = extend(Relations(), Assumption(Unknown, Unitary()))
    @test isequal(transform(X, Unknown; relations=facts), Unknown' * X * Unknown)

    second = FrameQubit(:second_frame_qubit)
    @test operator_matrix(transform(X * second.X, Z), (z, second.z)) == kron(-mx, mx)
    @test operator_matrix(transform(X, Z * second.X), (z, second.z)) == kron(-mx, I(2))
    @test_throws DimensionMismatch frame_transform(X, Z; derivative=second.X)

    generator = (1 // 3) * Z
    for order in 0:3
        term = Rational{Int}.(mx)
        expected = copy(term)
        ms = (1 // 3) * mz
        for n in 1:order
            term = ms * term - term * ms
            expected += term / factorial(n)
        end
        @test operator_matrix(lie_transform(X, generator; order), z) == expected
    end
    @test isequal(lie_transform(X, Z; order=0), X)
    @test operator_matrix(lie_transform(X * second.Z, Z; order=1), (z, second.z)) ==
        kron(mx + mz * mx - mx * mz, mz)
    @test operator_matrix(lie_transform(0 * X, Z; order=2), z) == zeros(2, 2)
    @test domain(lie_transform(0 * X * second.X, Z; order=2)) == domain(X * second.X)
    @test_throws ArgumentError lie_transform(X, Z; order=-1)
    @test_throws ArgumentError lie_transform(X, Z; order=3, max_terms=14)
    @test_throws ArgumentError lie_transform(X, z(0); order=1)
end

@testset "Frames by perturbation degree" begin
    @algebra SeriesQubit HilbertSpace(:series_qubit; dimension=2) begin
        @unitary X Z
        @basis z(n ∈ 0:1) begin
            @action X => z(1-n)
            @eigen Z => 1-2n
        end
    end
    (; X, Z, z) = SeriesQubit
    @variables g t
    mx, mz = [0 1; 1 0], [1 0; 0 -1]

    # Evaluate the Z rotation at t=0.
    idop = Z * Z
    dW = (-im * (3 // 2)) * Z
    dVadj = (-im * (5 // 2)) * idop
    H = 11Z
    first_frame = frame_transform(H, idop; derivative=dW, hbar=2)
    @test operator_matrix(first_frame, z) == 8mz
    # Noncommuting U=exp(iωtZ/2)Z and V=X exp(iνtX/2) at t=0.
    dZadj = (-im * (3 // 2)) * idop
    first_noncommuting = frame_transform(H + X, Z; derivative=dZadj, hbar=2)
    @test operator_matrix(frame_transform(first_noncommuting, X; derivative=dVadj, hbar=2), z) ==
        operator_matrix(frame_transform(H + X, Z * X;
                                       derivative=dZadj * X + Z * dVadj, hbar=2), z)
    @test operator_matrix(frame_transform(first_noncommuting, Z; derivative=dZadj', hbar=2), z) ==
        11mz + mx
    @test operator_matrix(frame_transform(H + X, idop; derivative=dW, hbar=2), z) ==
        operator_matrix(first_frame + transform(X, idop), z)

    # Directly multiply the degree-three Taylor polynomials of U and U†.
    S1, S2 = im * (2mx + 4mz), im * mz
    dS1, dS2 = im * (mx + 4mz), zero(S2)
    ident = Matrix{Int}(I, 2, 2)
    U = (ident, S1, S2 + S1^2 / 2, (S1*S2 + S2*S1) / 2 + S1^3 / 6)
    dU = (zero(ident), dS1, dS2 + (dS1*S1 + S1*dS1) / 2,
          (dS1*S2 + S1*dS2 + dS2*S1 + S2*dS1) / 2 +
          (dS1*S1^2 + S1*dS1*S1 + S1^2*dS1) / 6)
    A = (mz, mx, mx + mz, zero(mx))
    direct_product(left, right) =
        ntuple(k -> sum(left[j] * right[k-j+1] for j in 1:k), 4)
    direct = direct_product(direct_product(U, A), adjoint.(U))
    connection = direct_product(dU, adjoint.(U))
    target = direct .+ 2im .* connection
    matrix_result = SQT.frame_coefficients(A, (S1, S2), 3, (a, b) -> a*b - b*a;
                                           derivative=(dS1, dS2), hbar=2)
    @test all(isapprox.(matrix_result, target))

    @algebra SeriesObservableQubit HilbertSpace(:series_observable_qubit; dimension=2) begin
        @hermitian X Z
        @basis z(n ∈ 0:1) begin
            @action X => z(1-n)
            @eigen Z => 1-2n
        end
    end
    sx, sz, basis = SeriesObservableQubit.X, SeriesObservableQubit.Z, SeriesObservableQubit.z
    G = im * g * (t * sx + t^2 * sz) + im * g^2 * sz
    input = sz + g * sx + g^2 * (sx + sz)
    moved = frame_transform(input; generator=G, parameter=g, order=3, time=t, hbar=2)
    conjugated = transform(input; generator=G, parameter=g, order=3)
    function coefficient_matrix(expr::QExpr)
        if expr.method === identity
            value = only(expr.arguments)
            value isa Number && return coefficient_matrix(value)
            return operator_matrix(expr, basis)
        end
        values = map(coefficient_matrix, expr.arguments)
        return expr.method in ((+), (*)) ? foldl(expr.method, values) : expr.method(values...)
    end
    function coefficient_matrix(value::Number)
        evaluate_component(component) = Symbolics.value(Symbolics.substitute(component, Dict(t => 2)))
        return complex(evaluate_component(real(value)), evaluate_component(imag(value)))
    end
    for (value, expected) in ((moved, target), (conjugated, direct))
        coefficients = SQT.frame_polynomial(value, g, 3; max_terms=20000)
        for (coefficient, matrix) in zip(coefficients, expected)
            @test coefficient_matrix(coefficient) ≈ matrix
        end
    end

    @test operator_matrix(transform(X; generator=0 * Z, parameter=g, order=3), z) == mx
    @test_throws ArgumentError transform(X; generator=im * Z, parameter=g, order=3)
    @test_throws ArgumentError transform(X; generator=g * Z, parameter=g, order=3)
    @test_throws ArgumentError transform(X; generator=im * g * Z, parameter=2, order=3)
    @test_throws ArgumentError transform(X; generator=im * sin(g) * Z, parameter=g, order=3)
    @test_throws ArgumentError transform(X; generator=im * g * Z, parameter=g, order=3, max_terms=2)
    @test_throws ArgumentError transform(X; generator=im * g * Z, parameter=g, order=3, max_steps=0)
end

@testset "Generator across independent systems" begin
    @algebra FrameMode begin
        @hermitian N
        @operator a create
        @adjoints a => create
    end
    x, y = FrameMode(:generator_mode_x), FrameMode(:generator_mode_y)
    @variables g
    T = x.create * y.a
    H = x.N + y.N
    rotated = transform(H; generator=g * (T - T'), parameter=g, order=1)
    @test domain(rotated) == domain(H)
    @test codomain(rotated) == codomain(H)
    polynomial = x.N + g * y.N
    @test all(coefficient -> domain(coefficient) == domain(polynomial),
              SQT.frame_polynomial(polynomial, g, 1))
end

@testset "Exact frames for commuting generators and derivatives" begin
    @algebra ExactFrameQubit HilbertSpace(:exact_frame_qubit; dimension=2) begin
        @hermitian N X Y Z B
        @commutators begin
            [Z, X] => 2im * Y
            [Z, Y] => -2im * X
        end
        @basis z(n ∈ 0:1) begin
            @eigen N => n
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
            @action Y => im * (1 - 2n) * z(1 - n)
        end
    end

    @variables t ω g
    N, X, Z = ExactFrameQubit.N, ExactFrameQubit.X, ExactFrameQubit.Z
    z = ExactFrameQubit.z
    number_generator = im * ω * t * N
    @test frame_transform(101N; generator=number_generator, time=t, hbar=1) ==
          simplify((101 - ω) * N)
    @test simplify(frame_transform(101N; generator=number_generator, derivative=im * ω * N, hbar=1)) ==
          simplify((101 - ω) * N)
    @test simplify(frame_transform(101N; generator=number_generator, hbar=1)) == 101N
    @test simplify(transform(101N; generator=number_generator)) == 101N
    @test frame_transform(101N; generator=im * ω * N, time=t, hbar=1) == 101N

    guarded = im * (t / ω) * N
    @test_throws ArgumentError frame_transform(101N; generator=guarded, time=t, hbar=1)
    nonzero = Relations(; assumptions=(Assumption(ω, Nonzero()),))
    guarded_result = frame_transform(101N; generator=guarded, time=t, hbar=1, relations=nonzero)
    @test operator_matrix(substitute(guarded_result, ω => 2), z) == [0 0; 0 201//2]
    @test_throws ArgumentError frame_transform(101N; generator=im * t * N, time=t, hbar=1/ω)
    @test_throws ArgumentError frame_transform(101N; generator=im * t * N, time=t, hbar=Inf)
    guarded_hbar = frame_transform(101N; generator=im * t * N, time=t, hbar=1/ω,
                                   relations=nonzero)
    @test operator_matrix(substitute(guarded_hbar, ω => 2), z) == [0 0; 0 201//2]
    @test simplify(transform(X; generator=0 * N)) == X
    @test simplify(frame_transform(X; generator=0 * N, derivative=0 * N, hbar=1)) == X

    generator = -im * g * t^2 * Z / 2
    derivative = -im * g * t * Z
    H = X + 3Z
    moved = frame_transform(H; generator, time=t, hbar=2)
    explicit = frame_transform(H; generator, derivative, hbar=2)
    static = frame_transform(H; generator, hbar=2)
    conjugated = transform(H; generator)
    @test simplify(exp(generator) * H * exp(-generator)) == simplify(conjugated)
    @test simplify(static) == simplify(conjugated)

    second = ExactFrameQubit(:exact_frame_spectator)
    joint = frame_transform(H * second.X; generator, time=t, hbar=2)
    @test domain(joint) == domain(H * second.X)
    @test codomain(joint) == codomain(H * second.X)
    mx, mz = [0 1; 1 0], [1 0; 0 -1]
    identity_matrix = Matrix{Int}(I, 2, 2)
    for (amplitude, time) in ((0, 1), (0.37, 0), (0.48, -0.62), (-0.31, 0.7))
        replacements = Dict(g => amplitude, t => time)
        rotation = exp((-im * amplitude * time^2 / 2) * mz)
        original = rotation * (mx + 3mz) * rotation'
        connection = 2 * amplitude * time * mz
        for (expr, expected) in ((moved, original + connection), (explicit, original + connection),
                                 (static, original), (conjugated, original))
            matrix = operator_matrix(substitute(expr, replacements), z)
            @test numerical.(matrix) ≈ expected
        end
        matrix = operator_matrix(substitute(joint, replacements), (z, second.z))
        @test numerical.(matrix) ≈ kron(original, mx) + kron(connection, identity_matrix)
    end

    fourth_order = frame_transform(H; generator, parameter=g, order=4, time=t, hbar=2)
    point = Dict(g => 1 // 100, t => 1)
    exact_matrix = numerical.(operator_matrix(substitute(moved, point), z))
    series_matrix = numerical.(operator_matrix(substitute(fourth_order, point), z))
    @test exact_matrix ≈ series_matrix atol=1e-10 rtol=0

    B = ExactFrameQubit.B
    axis = X + B
    fixed_axis = frame_transform(axis; generator=im * (t + t^3) * axis, time=t)
    expected_axis = (-3t^2) * axis
    axis_context = SQT._transition_context(fixed_axis + expected_axis, Relations(), 4096)
    @test SQT._transition_zero(axis_context, fixed_axis - expected_axis, 0)
    premise = Assumption(B, Property(:exact_frame_local_commutation))
    rule = RewriteRule(commutator(Z, B), 0 * Z; premises=(premise,))
    inactive = Relations(rules=(rule,))
    active = extend(inactive, premise)
    @test_throws ArgumentError frame_transform(Z; generator=im * Z, derivative=im * B, relations=inactive)
    @test simplify(frame_transform(Z; generator=im * Z, derivative=im * B, hbar=1, relations=active),
                   active) == simplify(Z + (-1) * B, active)
    @test_throws ArgumentError frame_transform(Z; generator=im * Z, derivative=im * B, relations=inactive)

    @test_throws ArgumentError transform(X; generator=Z)
    @test_throws ArgumentError frame_transform(X; generator=Z, time=t)
    @test_throws ArgumentError frame_transform(X; generator, derivative=Z)
    @test_throws DimensionMismatch frame_transform(X; generator, derivative=im * second.Z)
    @test_throws ArgumentError frame_transform(X; generator, time=t, derivative)
    @test_throws ArgumentError frame_transform(X; generator, order=1)
    @test_throws ArgumentError frame_transform(X; generator, parameter=g)
    @test_throws ArgumentError transform(X; generator, order=1)
    @test_throws ArgumentError transform(X; generator, parameter=g)

    noncommuting = im * g * (t * X + t^2 * Z)
    @test_throws ArgumentError frame_transform(H; generator=noncommuting, time=t)
    @test_throws ArgumentError frame_transform(H; generator=im * Z, derivative=im * X)
    truncated = frame_transform(H; generator=noncommuting, parameter=g, order=1, time=t, hbar=1)
    first_order_expected = mx + 3mz + (1 // 100) * (
        im * ((mx + mz) * (mx + 3mz) - (mx + 3mz) * (mx + mz)) - mx - 2mz)
    @test operator_matrix(substitute(truncated, point), z) == first_order_expected
end

@testset "Formal oscillator generator frame" begin
    @algebra ExactFrameMode begin
        @hermitian N
        @operator a
        @commutators begin
            [N, a] => -a
        end
    end

    @variables t ω
    N, a = ExactFrameMode.N, ExactFrameMode.a
    generator = im * ω * t * N
    phase = cos(-ω * t) + im * sin(-ω * t)
    @test transform(a; generator) == phase * a
    @test frame_transform(a; generator, time=t, hbar=1) ==
          simplify(phase * a + (-ω) * N)
end
