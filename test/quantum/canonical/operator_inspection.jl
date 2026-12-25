using Symbolics: @variables, Num

@testset "Inspecting declarations on named operators" begin
    space = HilbertSpace(:operator_inspection_properties; dimension=2)
    tag = Property(:QDRef, :left, :a)
    other_tag = Property(:QDRef, :right, :a)
    A = operator(:a, space; properties=(tag,))
    same_A = operator(:a, space; properties=(Property(:QDRef, :left, :a),))
    other_A = operator(:a, space; properties=(other_tag,))
    B = operator(:B, space)

    properties = operator_properties(A)
    @test properties == (tag,)
    @test only(properties).predicate === :QDRef
    @test only(properties).parameters == (:left, :a)
    @test operator_properties(B) === ()
    @test operator_properties(same_A) == properties
    @test operator_properties(other_A) == (other_tag,)
    @test A == same_A && A != other_A
    @test Dict(A => :owned, other_A => :other)[same_A] === :owned

    unit = operator(identitymap(space))
    zero_operator = simplify(0 * A)
    ψ = ket(:ψ, space)
    for unsupported in (A * B, A + B, A', unit, zero_operator, ψ, ψ', QExpr(1))
        @test_throws ArgumentError operator_properties(unsupported)
    end
    @test is_identity_operator(unit)
    @test is_identity_operator(adjoint(unit; auto=false))
    @test !is_identity_operator(A) && !is_identity_operator(zero_operator)
    @test !is_identity_operator(ψ) && !is_identity_operator(QExpr(1))
    @test !is_adjoint_factor(A)
    @test is_adjoint_factor(A')
    @test operator_properties((A')') == properties

    @algebra InspectionAdjoints begin
        @hermitian H
    end
    @test !is_adjoint_factor(InspectionAdjoints.H')
    hermitian = operator(:H, space; properties=(SelfAdjoint(),))
    explicit = adjoint(hermitian; auto=false)
    @test is_adjoint_factor(explicit)
    @test_throws ArgumentError operator_properties(explicit)
end

@testset "Unitary and Hermitian operator predicates" begin
    @algebra InspectionTraits HilbertSpace(:operator_inspection_traits; dimension=2) begin
        @operator U :unitary
        @operator H :hermitian
        @operator X :unitary :hermitian
        @operator Z :hermitian :unitary
        @operator Unknown
        @basis z(n ∈ 0:1) begin
            @action X => z(1 - n)
            @eigen Z => 1 - 2n
        end
    end
    (; U, H, X, Z, Unknown, z, space) = InspectionTraits
    identity = operator(identitymap(space))

    @test is_unitary(U) === true
    @test is_hermitian(U) === false
    @test is_unitary(H) === false
    @test is_hermitian(H) === true
    for op in (X, Z, identity)
        @test is_unitary(op) && is_hermitian(op)
    end
    @test is_hermitian(adjoint(identity; auto=false))
    other = InspectionTraits(:operator_inspection_traits_other)
    @test is_hermitian((X * other.X)^0)
    @test !is_unitary(Unknown) && !is_hermitian(Unknown)
    @test is_unitary(U') && !is_hermitian(U')
    @test is_hermitian(H')
    @test is_hermitian(X + Z) && !is_unitary(X + Z)
    @test is_unitary(X * Z)
    @test operator_matrix(X * Z, z) != operator_matrix(Z * X, z)
    @test !is_hermitian(X * Z)
    @test !is_hermitian(Z * X)
    @test is_hermitian(Unknown + Unknown')
    @test !is_hermitian(Unknown + Unknown + Unknown')
    mixed = X * Unknown + H * U
    @test is_hermitian(mixed + mixed')

    unitary_scope = Relations(assumptions=(Assumption(Unknown, Unitary()),))
    hermitian_scope = Relations(assumptions=(Assumption(Unknown, SelfAdjoint()),))
    @test is_unitary(Unknown, unitary_scope) && !is_hermitian(Unknown, unitary_scope)
    @test is_hermitian(Unknown, hermitian_scope) && !is_unitary(Unknown, hermitian_scope)
    @test is_unitary(Unknown', unitary_scope)
    @test is_hermitian(Unknown', hermitian_scope)
    @test !is_unitary(Unknown) && !is_hermitian(Unknown)
end

@testset "Inspecting one expanded term preserves operator order and support" begin
    @variables g j
    left = HilbertSpace(:operator_inspection_left; dimension=2)
    right = HilbertSpace(:operator_inspection_right; dimension=2)
    A = operator(:A, left; properties=(Property(:QDRef, :left, :A),))
    B = operator(:B, right; properties=(Property(:QDRef, :right, :B),))
    term = g * A * B' * A
    factors = operator_factors(term)
    @test factors == (A, B', A)
    @test domain(factors[1]) == codomain(factors[1]) == Set((left,))
    @test domain(factors[2]) == codomain(factors[2]) == Set((right,))
    @test operator_properties(factors[1]) == operator_properties(A)
    @test operator_properties(factors[2]') == operator_properties(B)
    @test isequal(coefficient(term), g)
    @test coefficient(term) * reduce(*, factors) == term
    @test operator_factors(-term) == factors
    @test isequal(coefficient(-term), -g)
    @test operator_factors((A * B)') == (B', A')
    explicit_adjoint = adjoint(A; auto=false)
    @test operator_factors(explicit_adjoint) == (explicit_adjoint,)
    @test operator_factors(A^3) == (A, A, A)
    @test operator_factors((A * B)^2) == (A, B, A, B)

    unit = operator(identitymap(left))
    zero_operator = simplify(0 * A)
    @test operator_factors(unit) == (unit,)
    @test operator_factors(A * unit * B) == (A, unit, B)
    @test operator_factors(A^0) == (unit,)
    @test all(is_identity_operator, operator_factors((A * B)^0))
    @test Set(domain(factor) for factor in operator_factors((A * B)^0)) == Set((Set((left,)), Set((right,))))
    @test operator_factors(zero_operator) == (zero_operator,)
    @test domain(only(operator_factors(zero_operator))) == Set((left,))
    for zero_factor in (zero_operator, adjoint(zero_operator; auto=false))
        zero_term = g * zero_factor * B
        zero_factors = operator_factors(zero_term)
        @test zero_factors == (zero_factor, B)
        @test coefficient(zero_term) == 0
        rebuilt_zero = coefficient(zero_term) * reduce(*, zero_factors)
        @test domain(rebuilt_zero) == codomain(rebuilt_zero) == Set((left, right))
    end
    guarded = guarded_divide(1, g)
    for scalar in (2, 1 // 2, g, QExpr(g + 1), guarded)
        @test operator_factors(scalar) === ()
    end
    @test operator_factors(guarded * A) == (A,)
    guarded_zero = guarded * zero_operator * B
    @test operator_factors(guarded_zero) == (zero_operator, B)
    @test isequal(coefficient(guarded_zero), guarded)
    @test Assumption(g, Nonzero()) in domain_conditions(guarded_zero)

    @algebra InspectionLabels begin
        @operator R(k) :unitary
    end
    labeled = InspectionLabels.R(j) * InspectionLabels.R(2)
    @test operator_factors(labeled) == (InspectionLabels.R(j), InspectionLabels.R(2))
    @test free_indices(first(operator_factors(labeled))) == Set((j,))
    predicates = map(property -> property.predicate, operator_properties(InspectionLabels.R(j)))
    @test Set(predicates) == Set((:isometry, :coisometry))

    for unsupported in (A + B, A * (A + B), exp(g * A), A^g, A^Num(1 // 2),
                        ket(:ψ, left), adjoint(A * B; auto=false), adjoint(g * A; auto=false),
                        integral(g * A, g, (0, 1)), prod(A, j, 1:2),
                        propagator(A, (0, 1); time=g))
        @test_throws ArgumentError operator_factors(unsupported)
    end
end

@testset "Reloaded recipes expose complete projected words" begin
    @variables g
    space = HilbertSpace(:operator_inspection_projection; dimension=2)
    source_atom = operator(:a, space; properties=(Property(:QDRef, :source, :a),))
    target_atom = operator(:a, space; properties=(Property(:QDRef, :projected, :a),))
    recipe = @procedure begin
        @step substitute source_atom => target_atom
        @step expand
    end
    stored = IOBuffer()
    save_procedure(stored, recipe)
    reloaded = load_procedure(seekstart(stored); bindings=(; source_atom, target_atom))
    expression = g * (source_atom * source_atom' + source_atom)
    result = first(reloaded(expression))
    term = only(filter(t -> length(operator_factors(t)) == 2, terms(result)))
    factors = operator_factors(term)
    @test factors == (target_atom, target_atom')
    @test is_adjoint_factor(last(factors))
    @test all(factor -> only(operator_properties(factor)).parameters == (:projected, :a),
              (first(factors), last(factors)'))
    @test coefficient(term) * reduce(*, factors) == term

    ladder = [0 1; 0 0]
    projected = [1 0; 0 2]
    whole_products = Dict((target_atom, target_atom') => projected)
    @test whole_products[factors] != ladder * ladder'
    bindings = Dict(target_atom => ladder, reduce(*, factors) => whole_products[factors])
    @test compile(term, space, bindings)(2) == 2projected
end
