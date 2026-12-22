using Symbolics: @variables
import Symbolics
using LinearAlgebra: Diagonal, I, kron

@testset "Inspect a finite commutator closure" begin
    @algebra ClosureSpin HilbertSpace(:closure_spin; dimension=2) begin
        @operator X :hermitian
        @operator Y :hermitian
        @operator Z :hermitian
        @operator P Q
        @commutators begin
            [Z, X] => 2im * Y
            [Z, Y] => -2im * X
            [Z, P] => Q
            [Z, Q] => 2P
        end
        @basis z(n ∈ 0:1) begin
            @eigen Z => 1 - 2n
            @action X => z(1 - n)
            @action Y => im * (1 - 2n) * z(1 - n)
        end
    end

    @variables θ
    scale = -im * θ / 2
    S = scale * ClosureSpin.Z
    result = commutator_closure(S, ClosureSpin.X)
    @test result isa CommutatorClosureResult
    @test result.status === :closed
    @test result.reason === nothing
    @test result.operators == (ClosureSpin.X, ClosureSpin.Y)
    @test isequal(Matrix(result.matrix), [0 -θ; θ 0])
    @test result.coordinates == [1, 0]
    reconstructed = sum(result.coordinates[i] * op for (i, op) in enumerate(result.operators)
                        if !iszero(result.coordinates[i]))
    @test simplify(reconstructed) == ClosureSpin.X
    for (j, op) in enumerate(result.operators)
        image = sum(result.matrix[i, j] * basis for (i, basis) in enumerate(result.operators)
                    if !iszero(result.matrix[i, j]))
        @test simplify(image) == simplify(scale * simplify(commutator(ClosureSpin.Z, op)))
    end

    stopped = commutator_closure(S, ClosureSpin.X; max_steps=1)
    @test stopped.status === :inconclusive
    @test stopped.reason === :max_steps
    @test stopped.matrix === stopped.coordinates === nothing
    term_limit = commutator_closure(S, ClosureSpin.X; max_terms=1)
    @test term_limit.status === :inconclusive
    @test term_limit.matrix === term_limit.coordinates === nothing

    zero_input = commutator_closure(S, 0 * ClosureSpin.X)
    @test zero_input.status === :closed
    @test isempty(zero_input.operators) && isempty(zero_input.coordinates)
    @test size(zero_input.matrix) == (0, 0)

    X, Y, Z = ClosureSpin.X, ClosureSpin.Y, ClosureSpin.Z
    z = ClosureSpin.z
    U = exp(S)
    rotated_x = simplify(U * X * exp(-S))
    rotated_y = simplify(U * Y * adjoint(U; auto=false))
    @test rotated_x == simplify(cos(θ) * X + sin(θ) * Y)
    @test rotated_y == simplify(cos(θ) * Y + (-sin(θ)) * X)
    @test simplify(rotated_x) == rotated_x
    @test simplify(transform(X, U')) == rotated_x
    @test simplify(substitute(rotated_x, θ => 0)) == X
    @test simplify(substitute(U * X * exp(-S), θ => 0)) == X
    @test simplify(U * (X + Z) * U') == simplify(cos(θ) * X + Z + sin(θ) * Y)

    other = ClosureSpin(:closure_second_spin)
    joint = simplify(U * X * other.X * U')
    @test domain(joint) == domain(X * other.X)
    @test codomain(joint) == codomain(X * other.X)
    for angle in (-0.41, 0.0, 0.31)
        matrix_u = exp((-im * angle / 2) * [1 0; 0 -1])
        for (answer, pauli) in ((rotated_x, [0 1; 1 0]), (rotated_y, [0 -im; im 0]))
            @test numerical.(operator_matrix(substitute(answer, θ => angle), z)) ≈ matrix_u * pauli * matrix_u'
        end
        @test numerical.(operator_matrix(substitute(joint, θ => angle), (z, other.z))) ≈
              kron(matrix_u * [0 1; 1 0] * matrix_u', [0 1; 1 0])
    end

    @variables ϕ
    joint_generator = S - (im * ϕ / 2) * other.Z
    joint_u = exp(joint_generator)
    joint_sum = simplify(joint_u * (X + other.Y) * exp(-joint_generator))
    joint_product = simplify(joint_u * X * other.Y * exp(-joint_generator))
    for (angle, other_angle) in ((0.31, -0.2), (0.0, 0.7), (0.31, 0.0))
        Xmat, Ymat, Zmat = [0 1; 1 0], [0 -im; im 0], [1 0; 0 -1]
        identity = Matrix{Int}(I, 2, 2)
        matrix_u = kron(exp((-im * angle / 2) * Zmat), exp((-im * other_angle / 2) * Zmat))
        sum_matrix = kron(Xmat, identity) + kron(identity, Ymat)
        for (result, original) in ((joint_sum, sum_matrix), (joint_product, kron(Xmat, Ymat)))
            numeric = substitute(result, Dict(θ => angle, ϕ => other_angle))
            @test numerical.(operator_matrix(numeric, (z, other.z))) ≈ matrix_u * original * matrix_u'
        end
    end

    split_gap = sqrt(Symbolics.Num(2))
    even = (exp(split_gap) + exp(-split_gap)) / 2
    odd = ((1 // 2) * exp(split_gap) - (1 // 2) * exp(-split_gap)) / split_gap
    @test commutator_closure(Z, ClosureSpin.P).status === :closed
    @test simplify(exp(Z) * ClosureSpin.P * exp(-Z)) ==
          simplify(even * ClosureSpin.P + odd * ClosureSpin.Q)
    opaque_pair = U * exp(X) * exp(-S)
    @test simplify(opaque_pair) == opaque_pair
    opaque = commutator_closure(S, exp(ClosureSpin.X))
    @test opaque.status === :inconclusive
    @test opaque.reason === :unsupported_form
    @test opaque.matrix === opaque.coordinates === nothing
    @test_throws ArgumentError commutator_closure(S, ClosureSpin.X; max_steps=-1)
    @test_throws ArgumentError commutator_closure(S, ClosureSpin.X; max_terms=-1)
end

@testset "Commuting exponential frames and local inverse pairs" begin
    @algebra ClosureQubit HilbertSpace(:closure_qubit; dimension=2) begin
        @operator N :hermitian
        @operator X :unitary :hermitian
        @operator B
        @basis z(n ∈ 0:1) begin
            @eigen N => n
            @action X => z(1 - n)
        end
    end

    @variables t ω
    S = im * ω * t * ClosureQubit.N
    U = exp(S)
    H = 101 * ClosureQubit.N
    W = adjoint(U; auto=false)
    dU = im * ω * ClosureQubit.N * U
    @test satisfies(U, Unitary())
    @test satisfies(U', Unitary())
    @test satisfies(W, Unitary())
    guarded = exp(im * (t / ω) * ClosureQubit.N)
    inverse_pair = guarded * guarded'
    nonzero = Relations(; assumptions=(Assumption(ω, Nonzero()),))
    @test simplify(inverse_pair) == inverse_pair
    @test !satisfies(guarded, Unitary(), Relations(; assumptions=(Assumption(guarded, Unitary()),)))
    @test simplify(inverse_pair, nonzero) == operator(identitymap(ClosureQubit.space))
    @test simplify(U * ClosureQubit.N * U') == ClosureQubit.N
    @test simplify(U * ClosureQubit.N * W) == ClosureQubit.N
    @test simplify(U * ClosureQubit.N * W * ClosureQubit.X) ==
          ClosureQubit.N * ClosureQubit.X

    identity_op = operator(identitymap(ClosureQubit.space))
    inverse_product = simplify(U * exp(-S))
    @test inverse_product == identity_op
    @test domain(inverse_product) == domain(ClosureQubit.N)
    @test codomain(inverse_product) == codomain(ClosureQubit.N)

    @test simplify(transform(H, U')) == H
    moving = simplify(frame_transform(H, U'; derivative=dU'))
    @test moving == simplify((101 - ω) * ClosureQubit.N)
    @test isequal(simplify(ClosureQubit.z(1)' * moving * ClosureQubit.z(1)), 101 - ω)
    for frequency in (0, 100, 101)
        @test operator_matrix(substitute(moving, ω => frequency), ClosureQubit.z) ==
              [0 0; 0 101 - frequency]
    end

    unrelated = U * ClosureQubit.N * exp(im * t * ClosureQubit.X)'
    @test simplify(unrelated) == unrelated
    unproved = exp(im * t * ClosureQubit.B)
    @test !satisfies(unproved, Unitary())
    @test !satisfies(unproved', Unitary())
    @test_throws ArgumentError transform(H, unproved')
    @test_throws ArgumentError commutator_closure(S, ClosureQubit.z(0))

    dense = dense_domain(ClosureQubit.space, VectorSpace(:closure_dense, ComplexField()))
    restricted = operator(Map(:restricted, Hom(dense, ClosureQubit.space)))
    @test !satisfies(exp(im * t * restricted), Unitary())
    domain_pending = commutator_closure(S, restricted)
    @test domain_pending.status === :inconclusive
    @test domain_pending.reason === :unresolved_domain
    @test domain_pending.matrix === domain_pending.coordinates === nothing

    sum_operator = ClosureQubit.N + ClosureQubit.X
    same_sum = commutator_closure(sum_operator, sum_operator)
    @test same_sum.status === :closed
    @test all(iszero, same_sum.matrix)
    @test same_sum.operators == (sum_operator,)
    @test same_sum.coordinates == [1]
    @test simplify(exp(im * t * sum_operator) * sum_operator *
                   exp(-im * t * sum_operator)) == sum_operator
end

@testset "Single-gap formal oscillator conjugation" begin
    @algebra ClosureBoson begin
        @operator N :hermitian
        @operator a
        @commutators begin
            [N, a] => -a
        end
    end

    @variables t ω
    S = im * ω * t * ClosureBoson.N
    U = exp(S)
    result = commutator_closure(S, ClosureBoson.a)
    @test result.status === :closed
    @test result.operators == (ClosureBoson.a,)
    @test isequal(only(result.matrix), -im * ω * t)
    @test result.coordinates == [1]
    @test simplify(commutator(ClosureBoson.N, ClosureBoson.a)) == -ClosureBoson.a

    angle = -ω * t
    expected = (cos(angle) + im * sin(angle)) * ClosureBoson.a
    actual = simplify(U * ClosureBoson.a * U')
    @test actual == expected
    @test simplify(actual) == actual

    other = ClosureBoson(:other)
    @test simplify(U * other.a * U') == simplify(
        operator(identitymap(ClosureBoson.space)) * other.a)
end

@testset "Closure uses only active rule scope" begin
    @algebra ClosureLocal begin
        @operator G :hermitian
        @operator A
    end
    @variables t
    premise = Assumption(ClosureLocal.G, Property(:closure_enabled))
    lhs = commutator(ClosureLocal.G, ClosureLocal.A)
    rule = RewriteRule(lhs, ClosureLocal.A; premises=(premise,))
    inactive = Relations(rules=(rule,))
    active = extend(inactive, premise)
    S = im * t * ClosureLocal.G
    raw = exp(S) * ClosureLocal.A * exp(-S)
    @test commutator_closure(S, ClosureLocal.A; relations=inactive).status === :inconclusive
    @test simplify(raw, inactive) == raw
    proved = commutator_closure(S, ClosureLocal.A; relations=active)
    @test proved.status === :closed
    @test proved.operators == (ClosureLocal.A,)
    @test isequal(only(proved.matrix), im * t)
    @test simplify(raw, active) == (cos(t) + im * sin(t)) * ClosureLocal.A
    @test simplify(raw, inactive) == raw

    competing = RewriteRule(lhs, 2 * ClosureLocal.A; premises=(premise,))
    contradictory = extend(active, competing)
    @test_throws ArgumentError commutator_closure(S, ClosureLocal.A; relations=contradictory)
end

@testset "Terminating boson displacement" begin
    @algebra ClosureOscillator begin
        @operator a
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
    end

    @variables x y
    α = x + im * y
    a = ClosureOscillator.a
    Iₐ = operator(identitymap(ClosureOscillator.space))
    S = α * a' - conj(α) * a
    U = exp(S)
    result = commutator_closure(S, a)
    @test result.status === :closed
    @test result.operators == (a, Iₐ)
    @test isequal(Matrix(result.matrix), [0 0; -α 0])
    shifted = simplify(U * a * exp(-S))
    @test shifted == simplify(a + (-α) * Iₐ)
    @test domain(shifted) == domain(a)
    @test simplify(substitute(U * a * exp(-S), Dict(x => 0, y => 0))) == a
    rational_shift = simplify(substitute(U * a * exp(-S), Dict(x => 2//3, y => 0)))
    @test rational_shift == simplify(a + (-2//3) * Iₐ)

    squared = simplify(U * a * a * exp(-S))
    @test squared == simplify(a * a + (-2 * α) * a + α^2 * Iₐ)
    @test simplify(substitute(squared, Dict(x => 0, y => 0))) == a * a
    zero = simplify(U * (0 * a) * exp(-S))
    @test zero == simplify(0 * a)
    @test domain(zero) == domain(a)
    @test codomain(zero) == codomain(a)
end

@testset "Two coupled oscillator modes" begin
    @algebra ClosureExchangeMode begin
        @operator N :hermitian
        @operator a create
        @adjoints begin
            a => create
        end
        @commutators begin
            [N, a] => -a
            [N, create] => create
            [a, create] => 1
        end
        @products begin
            create * a => N
        end
        @basis fock(n ∈ ℕ₀) begin
            @eigen N => n
            @action a => sqrt(n) * fock(n - 1)
            @action create => sqrt(n + 1) * fock(n + 1)
        end
    end

    @variables θ g Δ
    first = ClosureExchangeMode(:closure_exchange_first)
    second = ClosureExchangeMode(:closure_exchange_second)
    T = first.a' * second.a
    B, C = T + T', first.N - second.N
    K = T - T'
    H = (Δ / 2) * C + g * B
    U = exp(θ * K)
    @test commutator_closure(θ * K, C).status === :closed

    answer = simplify(U * H * exp(-θ * K))
    c = (Δ / 2) * cos(2θ) + g * sin(2θ)
    b = g * cos(2θ) - (Δ / 2) * sin(2θ)
    one_particle = [(0, 1), (1, 0)]
    symbolic = operator_matrix(answer, (first.fock, second.fock); labels=one_particle)
    @test all(iszero(Symbolics.simplify(entry; expand=true)) for entry in symbolic - [-c b; b c])

    for total in 0:3
        labels = [(n, total - n) for n in 0:total]
        exchange = zeros(total + 1, total + 1)
        for n in 0:total-1
            exchange[n + 2, n + 1] = sqrt((n + 1) * (total - n))
        end
        difference = Diagonal(collect(-total:2:total))
        for angle in (0, 0.19, -0.27)
            unitary = exp(angle * (exchange - exchange'))
            original = (3 / 2) * difference + 0.47 * (exchange + exchange')
            numeric = substitute(answer, Dict(θ => angle, Δ => 3, g => 0.47))
            @test numerical.(operator_matrix(numeric, (first.fock, second.fock); labels)) ≈
                  unitary * original * unitary'
        end
    end
end

@testset "Recurrence through cancellation across words" begin
    @algebra ClosureCancellation begin
        @operator G A B C P X Y Z
        @commutators begin
            [G, A] => B + C
            [G, B] => A * P
            [G, C] => -1 * (A * P)
            [G, X] => Y + Z
            [G, Y] => X * P
            [G, Z] => -1 * (X * P) - X
            [G, P] => 0
        end
    end

    G, A = ClosureCancellation.G, ClosureCancellation.A
    B, C = ClosureCancellation.B, ClosureCancellation.C
    result = commutator_closure(G, A)
    @test result.status === :closed
    @test result.operators == (A, B + C)
    @test result.coordinates == [1, 0]
    @test Matrix(result.matrix) == [0 0; 1 0]
    @test simplify(exp(G) * A * exp(-G)) == simplify(A + B + C)

    X, Y, Z = ClosureCancellation.X, ClosureCancellation.Y, ClosureCancellation.Z
    rotated = commutator_closure(G, X)
    @test rotated.status === :closed
    @test rotated.operators == (X, Y + Z)
    @test rotated.coordinates == [1, 0]
    @test Matrix(rotated.matrix) == [0 -1; 1 0]
    @test simplify(exp(G) * X * exp(-G)) ==
          simplify(cos(Symbolics.Num(1)) * X + sin(Symbolics.Num(1)) * Y + sin(Symbolics.Num(1)) * Z)

    @variables t
    scaled_generator = t * G
    scaled = exp(scaled_generator) * X * exp(-scaled_generator)
    unknown = commutator_closure(scaled_generator, X)
    @test unknown.status === :inconclusive
    @test unknown.matrix === unknown.coordinates === nothing
    @test simplify(scaled) == scaled
    nonzero = Relations(; assumptions=(Assumption(t, Nonzero()),))
    proved = commutator_closure(scaled_generator, X; relations=nonzero)
    @test proved.status === :closed
    @test isequal(Matrix(proved.matrix), [0 -(t^2); 1 0])
    @test simplify(scaled, nonzero) != scaled
    @test simplify(scaled) == scaled

    for (limits, reason) in (((max_steps=1,), :max_steps), ((max_terms=1,), :max_terms))
        stopped = commutator_closure(G, A; limits...)
        @test stopped.status === :inconclusive
        @test stopped.reason === reason
        @test stopped.matrix === stopped.coordinates === nothing
    end

    @algebra ClosureGrowth begin
        @operator G A P
        @commutators begin
            [G, A] => A * P
            [G, P] => 0
        end
    end

    growing = commutator_closure(ClosureGrowth.G, ClosureGrowth.A; max_steps=4)
    @test growing.status === :inconclusive
    @test growing.reason === :max_steps
    @test growing.matrix === growing.coordinates === nothing
    raw = exp(ClosureGrowth.G) * ClosureGrowth.A * exp(-ClosureGrowth.G)
    @test simplify(raw) == raw
end

@testset "Unknown commutators cancel with a known remainder" begin
    @algebra ClosureMixed begin
        @operator G X Y A
        @commutators begin
            [G, X] => A
            [G, Y] => A
            [G, A] => X + Y
            [X, A] => 0
            [Y, A] => 0
        end
    end

    A, X, Y = ClosureMixed.A, ClosureMixed.X, ClosureMixed.Y
    S = ClosureMixed.G + X + Y
    @test commutator_closure(S, X).status === :inconclusive
    closure = commutator_closure(S, A)
    @test closure.status === :closed
    @test closure.operators == (A, X + Y)
    @test closure.coordinates == [1, 0]
    @test Matrix(closure.matrix) == [0 2; 1 0]

    gap = sqrt(Symbolics.Num(2))
    forward, backward = exp(gap), exp(-gap)
    even = (forward + backward) / 2
    odd = ((1 // 2) * forward - (1 // 2) * backward) / gap
    @test simplify(exp(S) * A * exp(-S)) == simplify(even * A + odd * X + odd * Y)
end

@testset "Coupled recurrences and repeated roots" begin
    @algebra ClosureBlock HilbertSpace(:closure_block; dimension=3) begin
        @operator G J R H X Y
        @commutators begin
            [G, X] => X
            [G, Y] => Y
            [J, X] => Y
            [J, Y] => 0
            [R, X] => Y
            [R, Y] => -X
            [H, X] => 0
            [H, Y] => Y
        end
        @basis z(n ∈ 1:3) begin
            @action X => n == 3 ? z(2) : 0
            @action Y => n == 3 ? z(1) : 0
        end
    end

    @variables λ θ δ
    X, Y, z = ClosureBlock.X, ClosureBlock.Y, ClosureBlock.z
    jordan = λ * ClosureBlock.G + θ * ClosureBlock.J
    shifted = λ * ClosureBlock.G + θ * ClosureBlock.R
    split = ClosureBlock.J + δ * ClosureBlock.H
    conjugate(S) = exp(S) * X * exp(-S)

    jordan_result = simplify(conjugate(jordan))
    shifted_result = simplify(conjugate(shifted))
    @test jordan_result != conjugate(jordan)
    @test shifted_result != conjugate(shifted)

    held = conjugate(split)
    @test commutator_closure(split, X).status === :closed
    @test simplify(held) == held
    approximate = substitute(held, δ => 0.4)
    @test simplify(approximate) == approximate
    scope = Relations(; assumptions=(Assumption(δ, Nonzero()),))
    split_result = simplify(held, scope)
    @test split_result != held
    @test simplify(held) == held

    Gmat = Diagonal([1, 1, 0])
    Hmat = Diagonal([1, 0, 0])
    Jmat = [0 1 0; 0 0 0; 0 0 0]
    Rmat = Jmat - Jmat'
    Xmat = [0 0 0; 0 0 1; 0 0 0]
    for (shift, angle) in ((0, 0), (0.37, 0), (0, -0.25), (-0.22, 0.4))
        for (answer, generator) in ((jordan_result, shift * Gmat + angle * Jmat),
                                    (shifted_result, shift * Gmat + angle * Rmat))
            numeric = substitute(answer, Dict(λ => shift, θ => angle))
            @test numerical.(operator_matrix(numeric, z)) ≈ exp(generator) * Xmat * exp(-generator)
        end
    end
    for gap in (-0.4, 0.4, 1.1)
        numeric = substitute(split_result, δ => gap)
        generator = Jmat + gap * Hmat
        @test numerical.(operator_matrix(numeric, z)) ≈ exp(generator) * Xmat * exp(-generator)
    end
    degenerate = simplify(substitute(held, δ => 0))
    @test operator_matrix(degenerate, z) == Xmat + Jmat * Xmat
end

@testset "Exact single-mode squeezing" begin
    @algebra ClosureSqueeze begin
        @operator a
        @order a' a
        @commutators begin
            [a, a'] => 1
        end
        @basis fock(n ∈ ℕ₀) begin
            @action a => sqrt(n) * fock(n - 1)
            @action a' => sqrt(n + 1) * fock(n + 1)
        end
    end

    @variables r
    a = ClosureSqueeze.a
    S = (r / 2) * (a * a - a' * a')
    closure = commutator_closure(S, a)
    @test closure.status === :closed
    @test closure.operators == (a, a')
    @test isequal(Matrix(closure.matrix), [0 r; r 0])
    squeezed = simplify(exp(S) * a * exp(-S))
    @test squeezed != exp(S) * a * exp(-S)
    for scale in (-0.4, 0, 0.6)
        input = exp(scale * [0 1; 1 0]) * [1, 0]
        output = numerical.(operator_matrix(substitute(squeezed, r => scale), ClosureSqueeze.fock; labels=0:1))
        @test output ≈ [0 input[1]; input[2] 0]
    end
end
