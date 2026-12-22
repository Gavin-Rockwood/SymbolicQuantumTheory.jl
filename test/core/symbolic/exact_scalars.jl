import Symbolics
import SymbolicUtils

const exact_scalar_callback_count = Ref(0)
function exact_scalar_opaque(x)
    exact_scalar_callback_count[] += 1
    return x + 1
end
Symbolics.@register_symbolic exact_scalar_opaque(x)

@testset "Scalar expansion preserves the coefficient domain" begin
    reduce = SymbolicQuantumTheory.reduce_exact_scalar
    Symbolics.@variables x y EC EJ
    @test isequal(reduce((x + y)^2 - x^2 - y^2), 2x*y)

    ratio = 2EC / EJ
    coefficient = -EJ * ratio^(1 // 2) - (1 // 2) * EJ * ratio
    @test isequal(reduce(coefficient), -EC - EJ * sqrt(ratio))

    # Keep Symbolics' usual eager canonicalization out of these input trees.
    held(method, arguments...) = Symbolics.Num(SymbolicUtils.term(
        method, map(Symbolics.value, arguments)...))
    quotient = held(/, x, x)
    square = held(^, held(sqrt, x), 2)
    @test reduce(quotient) === quotient
    @test reduce(square) === square
    nonnegative = Relations(; assumptions=(Assumption(x, Nonnegative()),))
    @test isequal(reduce(square, nonnegative), x)

    high_power = (x + y)^10000
    @test reduce(high_power) === high_power
    opaque = exact_scalar_opaque(x)
    expression = (opaque + y)^2
    @test reduce(expression) === expression
    @test exact_scalar_callback_count[] == 0
end

@testset "Reciprocal roots retain their domain during scalar collection" begin
    reduce = SymbolicQuantumTheory.reduce_exact_scalar
    @test which(simplify, Tuple{Symbolics.Num}).module !== SymbolicQuantumTheory
    Symbolics.@variables x y
    r = 2x/y
    root = sqrt(r)
    right = y*root - (1 // 2)*y*r
    retained = 4x/root - x
    positive = Relations(; assumptions=(Assumption(x, Nonnegative()), Assumption(x, Nonzero()),
                                       Assumption(y, Nonnegative()), Assumption(y, Nonzero())))
    nonnegative = Relations(; assumptions=(Assumption(x, Nonnegative()), Assumption(y, Nonnegative())))
    for denominator in (root, r^(1 // 2))
        d = 2x/denominator + right
        @test isequal(reduce(d), retained)
        @test isequal(reduce(d, nonnegative), retained)
        @test isequal(simplify(d, positive; expand=true), sqrt(8x*y) - x)
    end
    @test isequal(reduce(y*root), y*root)
    @test isequal(reduce(2x/root - y*root), 2x/root - y*root)
    unrelated = 2x/root + y*sqrt(3x/y)
    @test isequal(reduce(unrelated), unrelated)
    negative_inputs = Dict(x => -2, y => -1)
    @test numerical(Symbolics.substitute(reduce(2x/root + right), negative_inputs)) ≈ -2

    Symbolics.@variables z w
    s = 2z/w
    two_gaps = 2x/root + right + 2z/s^(1 // 2) + w*sqrt(s) - (1 // 2)*w*s
    all_positive = extend(positive, Assumption(z, Nonnegative()), Assumption(z, Nonzero()),
                          Assumption(w, Nonnegative()), Assumption(w, Nonzero()))
    @test isequal(reduce(two_gaps), retained + 4z/sqrt(s) - z)
    @test isequal(reduce(two_gaps, positive), sqrt(8x*y) - x + 4z/sqrt(s) - z)
    @test isequal(simplify(two_gaps, all_positive; expand=true), sqrt(8x*y) - x + sqrt(8z*w) - z)
    separate_roots = x/sqrt(y) + w/sqrt(z)
    @test isequal(reduce(separate_roots, all_positive), separate_roots)
end

@testset "Exact symbolic scalars and explicit approximations" begin
    exact = SymbolicQuantumTheory.exact_scalar_call
    reduce = SymbolicQuantumTheory.reduce_exact_scalar
    Num = Symbolics.Num
    Symbolics.@variables θ

    c, s = exact(cos, 2), exact(sin, 2)
    @test isequal(c, cos(Num(2)))
    @test isequal(s, sin(Num(2)))
    @test isequal(exact(cos, -2), c)
    @test isequal(exact(sin, -2), -s)
    @test exact(cos, 0) === 1
    @test exact(sin, 0 // 1) === 0
    @test exact(exp, Num(0)) === 1
    @test reduce(exp(Num(0))) === 1
    @test reduce(sin(Num(0))) === 0
    @test reduce(cos(Num(0))) === 1
    @test reduce(sqrt(Num(9))) === 3
    @test exact(cos, 2f0) === cos(2f0)
    @test exact(sqrt, 9 // 4) === 3 // 2
    @test isequal(exact(sqrt, 2), sqrt(Num(2)))
    @test_throws DomainError exact(sqrt, -1)
    @test isequal(exact(exp, 2im), c + im * s)
    @test isequal(exact(exp, im * θ), cos(θ) + im * sin(θ))
    @test isequal(Symbolics.substitute(exact(cos, θ), Dict(θ => 2)), c)

    @test reduce(2 // 1) === 2
    @test reduce(2 + 0im) === 2
    @test reduce(2 + 3im) === 2 + 3im
    @test isone(reduce(c^2 + s^2))
    @test isequal(reduce(sqrt(θ^2)), sqrt(θ^2))
    quotient = guarded_divide(θ, θ)
    @test reduce(quotient) === quotient

    @test numerical(1 // 3) === 1/3
    @test numerical(1f0) === 1f0
    @test numerical(c) ≈ cos(2.0)
    @test numerical(Num(π)) === Float64(π)
    @test numerical(Num(π) + 2) ≈ Float64(π) + 2
    @test numerical(1 / sqrt(Num(2))) ≈ 1 / sqrt(2.0)
    @test numerical(θ / sqrt(Num(2))) === θ / sqrt(Num(2))
    @test numerical(cos(Num(π))) ≈ -1
    @test numerical(exact(cos, 2im)) ≈ cos(2im)
    @test numerical(exact(sin, 2im)) ≈ sin(2im)
    @test exact(cos, 2im) isa Num
    @test exact(sin, 2im) isa Complex{Num}
    @test numerical(exact(sqrt, 2)) ≈ sqrt(2.0)
    @test numerical(c + im * s) ≈ exp(2im)
    @test numerical(θ * c) === θ * c
    phase = complex(c, θ)
    @test numerical(phase) === phase
    @test numerical(sqrt(θ^2)) === sqrt(θ^2)
    @test_throws DomainError numerical(sqrt(Num(-1)))
    @test_throws OverflowError numerical(exp(Num(1000)))

    opaque = exact_scalar_opaque(Num(2))
    @test numerical(opaque) === opaque
    @test reduce(opaque) === opaque
    Symbolics.@variables β::Complex
    @test isequal(reduce(β), β)
    @test numerical(β) === β
    @test exact_scalar_callback_count[] == 0

    V = VectorSpace(:exact_coefficient_vector, ComplexField())
    v = Point(V, :v)
    @test collect_coefficients(c^2 * v + s^2 * v) == v
    @test collect_coefficients((c^2 + s^2) * v) == v
end

@testset "Positive reciprocal roots in staged coefficients" begin
    Symbolics.@variables x y
    facts = Relations(positive=(x, y))
    r = 2x/y
    root = sqrt(r)
    offset = -(1//4)*x - y

    @test isequal(simplify(offset + 2x/root, facts), offset + sqrt(2x*y))
    @test isequal(simplify(offset - 2x/root, facts), offset - sqrt(2x*y))
    staged = simplify(2x/root, facts) + simplify(y*root, facts) - x
    @test isequal(simplify(staged, facts), sqrt(8x*y) - x)
    staged_offset = offset + simplify(x/root, facts) + (1//2)*y*root
    @test isequal(simplify(staged_offset, facts), offset + sqrt(2x*y))
    @test isequal(simplify(sqrt(x^2), facts), x)
    @test isequal(simplify(sqrt(x^2), Relations()), sqrt(x^2))
    reciprocal = (x/y)^(1//4) * (y/x)^(1//4)
    unit = simplify(reciprocal, facts)
    @test unit isa Integer && isone(unit) && isequal(simplify(unit, facts), unit)
end
