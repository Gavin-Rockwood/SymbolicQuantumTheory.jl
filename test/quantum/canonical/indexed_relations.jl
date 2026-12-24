using Symbolics: @variables, Num
using LinearAlgebra: kron

@testset "Indexed commutators and anticommutators" begin
    scale = 1
    @algebra IndexedSpin begin
        @operator Sx(i) :hermitian
        @operator Sy(i) :hermitian
        @operator Sz(i) :hermitian
        @operator C(i,s)
        @operator P(i,s)
        @operator R(i,s)
        @operator T(i,s)
        @commutators begin
            [Sx(i), Sy(j)] => im * scale * delta(i,j) * Sz(i)
            commutator(P(i,s), R(j,s)) => delta(i,j) * T(i,s)
            anticommutator(C(i,s), C(j,t)') => delta(i,j) * delta(s,t)
        end
    end

    @variables i j s t
    spin = IndexedSpin(:indexed_spin)
    unit = operator(identitymap(spin.space))
    zero_op = simplify(0 * unit)
    @test quantum_role(zero_op) === :operator
    @test domain(zero_op) == codomain(zero_op) == Set((spin.space,))

    same = commutator(spin.Sx(2), spin.Sy(2))
    split = commutator(spin.Sx(2), spin.Sy(3))
    symbolic = commutator(spin.Sx(i), spin.Sy(j))
    @test simplify(same) == im * spin.Sz(2)
    @test simplify(split) == zero_op
    @test simplify(symbolic) == im * delta(i,j) * spin.Sz(i)
    @test free_indices(sum(simplify(symbolic), i, 1:3)) == Set((j,))
    @test simplify(symbolic, Relations(equations=(Equation(j,i),))) == im * spin.Sz(i)
    @test simplify(symbolic) == im * delta(i,j) * spin.Sz(i)
    @test simplify(commutator(spin.Sy(2), spin.Sx(2))) == -im * spin.Sz(2)
    ordered = order_operators(spin.Sx(2)*spin.Sy(2), (spin.Sy(2),spin.Sx(2)))
    @test ordered == spin.Sy(2)*spin.Sx(2) + im*spin.Sz(2)

    repeated = commutator(spin.P(3,s), spin.R(3,t))
    @test simplify(repeated) == repeated
    @test simplify(repeated, Relations(equations=(Equation(t,s),))) == spin.T(3,s)
    @test simplify(repeated) == repeated
    @test simplify(commutator(spin.P(3,1), spin.R(3,2))) ==
          commutator(spin.P(3,1), spin.R(3,2))
    @test simplify(anticommutator(spin.C(i,s), spin.C(j,t)')) ==
          delta(i,j) * delta(s,t) * unit
    @test simplify(anticommutator(spin.C(1,2), spin.C(1,2)')) == unit
    @test simplify(anticommutator(spin.C(1,2), spin.C(2,2)')) == zero_op

    doubled = IndexedSpin(:copied_spin; scale=2)
    @test simplify(commutator(doubled.Sx(2), doubled.Sy(2))) == 2im * doubled.Sz(2)
    @test simplify(same) == im * spin.Sz(2)
    alternate = IndexedSpin(spin.space; scale=2)
    @test_throws ArgumentError commutator(spin.Sx(2), alternate.Sy(2))

    X = (1//2) * [0 1; 1 0]
    Y = (1//2) * [0 -im; im 0]
    Z = (1//2) * [1 0; 0 -1]
    I₂ = [1 0; 0 1]
    site1, same_site, other_site = kron(X,I₂), kron(Y,I₂), kron(I₂,Y)
    @test site1 * same_site - same_site * site1 == im * kron(Z,I₂)
    @test site1 * other_site - other_site * site1 == zeros(4,4)
end

@testset "Guarded equations and directed indexed words" begin
    @algebra IndexedRelations begin
        @operator B(i) :unitary
        @operator L(i)
        @operator R(i)
        @operator T(i,j)
        @operator E(i,j)
        @operator P(i)
        @relations begin
            @when (abs(i-j) > 1) B(i)*B(j) == B(j)*B(i)
            @when (j == i+1) B(i)*B(j)*B(i) == B(j)*B(i)*B(j)
            @when (j == i+1) L(i)*R(j) => T(i,j)
            E(i,j)*E(j,k) => E(i,k)
        end
    end
    @variables i j
    word = IndexedRelations(:indexed_words)
    zero_op = simplify(0 * operator(identitymap(word.space)))
    distant, exchanged = word.B(1)*word.B(4), word.B(4)*word.B(1)
    @test simplify(distant - exchanged) == zero_op
    @test simplify(exchanged - distant) == zero_op
    @test simplify(distant) == distant
    @test simplify(exchanged) == exchanged
    @test order_operators(distant, (word.B(4),word.B(1))) == exchanged
    neighboring = word.B(1)*word.B(2)
    @test simplify(neighboring - word.B(2)*word.B(1)) != zero_op
    @test order_operators(neighboring, (word.B(2),word.B(1))) == neighboring

    left = word.B(i)*word.B(j)*word.B(i)
    right = word.B(j)*word.B(i)*word.B(j)
    adjacent = Relations(equations=(Equation(j,i+1),))
    @test simplify(left-right) != zero_op
    @test simplify(left-right, adjacent) == zero_op
    @test simplify(right-left, adjacent) == zero_op
    @test simplify(left, adjacent) == left
    @test simplify(left-right) != zero_op

    separated = Relations(positive=(abs(i-j)-1,))
    swap = word.B(i)*word.B(j) - word.B(j)*word.B(i)
    @test simplify(swap) != zero_op
    @test simplify(swap, separated) == zero_op
    @test simplify(swap) != zero_op

    prefix, suffix = word.P(7), word.P(9)
    directed = prefix*word.L(i)*word.R(j)*suffix
    @test simplify(directed) == directed
    @test simplify(directed, adjacent) == prefix*word.T(i,j)*suffix
    @test simplify(directed) == directed
    known = prefix*word.L(1)*word.R(2)*suffix
    @test simplify(known; max_steps=1) == prefix*word.T(1,2)*suffix
    @test_throws ArgumentError simplify(known; max_steps=0)
    @test simplify(prefix*word.E(1,2)*word.E(2,3)*suffix) == prefix*word.E(1,3)*suffix
    mismatch = prefix*word.E(1,2)*word.E(4,3)*suffix
    @test simplify(mismatch) == mismatch

    copy = word(:copied_words)
    copied = copy.L(1)*copy.R(2)
    @test simplify(copied) == copy.T(1,2)
    mixed = word.L(1)*copy.R(2)
    @test simplify(mixed) == mixed
end

@testset "Guarded brackets, indexed powers, and relation summaries" begin
    @algebra IndexedPowerRules begin
        @operator X(i)
        @operator Y(i)
        @operator P(i)
        @operator R(i)
        @operator D(i)
        @operator E(i)
        @commutators begin
            @when (i < j) commutator(X(i), Y(j)) => X(i) + Y(j)
        end
        @relations begin
            P(i)*R(i) => X(i)^2
            D(i)*E(i) => X(i)^i
            P(i)*R(j) == R(j)*P(i)
        end
    end

    @variables i j
    rule = IndexedPowerRules(:indexed_power_rules)
    @test simplify(rule.P(1)*rule.R(1)) == rule.X(1)^2
    held = rule.D(i)*rule.E(i)
    @test simplify(held) == held
    @test simplify(held, Relations(equations=(Equation(i,Num(3)),))) == rule.X(i)^3
    @test simplify(held) == held
    @test simplify(commutator(rule.X(1), rule.Y(3))) == rule.X(1) + rule.Y(3)
    unproven = commutator(rule.X(i), rule.Y(j))
    contradicted = commutator(rule.X(3), rule.Y(1))
    @test simplify(unproven) == unproven
    @test simplify(contradicted) == contradicted

    summary = repr(MIME"text/plain"(), rule)
    brackets = findfirst(r"\bCommutators\b", summary)
    relations = findfirst(r"\bRelations\b", summary)
    @test brackets !== nothing && relations !== nothing && first(brackets) < first(relations)
end

@testset "Invalid indexed declarations" begin
    for declaration in (
        :(@algebra InvalidGuard begin
            @operator B(i)
            @relations begin
                @when (i+j) B(i)*B(j) == B(j)*B(i)
            end
        end),
        :(@algebra DuplicateIndexedRule begin
            @operator B(i)
            @operator C(i)
            @relations begin
                @when (abs(i-j) > 1) B(i)*B(j) => C(i)*C(j)
                @when (abs(p-q) > 1) B(p)*B(q) => C(p)*C(q)
            end
        end),
        :(@algebra OppositeIndexedRules begin
            @operator B(i)
            @operator C(i)
            @relations begin
                B(i)*C(i) => C(i)*B(i)
                C(i)*B(i) => B(i)*C(i)
            end
        end),
        :(@algebra UnboundEqualityLabel begin
            @operator B(i)
            @relations begin
                B(i)*B(j) == B(j)*B(k)
            end
        end),
        :(@algebra UnboundDirectedSingleton begin
            @operator B(i)
            @relations begin
                B(i) => B(j)
            end
        end),
        :(@algebra UnknownIndexedRhs begin
            @operator B(i)
            @relations begin
                B(i)*B(i) => no_such_operator(i)
            end
        end),
    )
        @test_throws ArgumentError macroexpand(@__MODULE__, declaration)
    end

    @test_throws ArgumentError Core.eval(@__MODULE__, :(@algebra UnboundIndexedCapture begin
        @operator B(i)
        @relations begin
            B(i)*B(i) => B(missing_indexed_label)
        end
    end))

    foreign = operator(:external, HilbertSpace(:other_indexed_system))
    @test_throws ArgumentError begin
        @algebra ForeignIndexedRhs begin
            @operator B(i)
            @relations begin
                B(i)*B(i) => foreign
            end
        end
    end
end

@testset "Indexed division keeps denominator requirements" begin
    @algebra IndexedDivision begin
        @operator P(i)
        @operator ZeroScale(i)
        @operator Quotient(i)
        @operator GuardedZero(i)
        @operator GuardedQuotient(i)
        @operator RationalZero(i)
        @operator NegativePower(i)
        @operator Nested(i)
        @operator GuardOperand(i)
        @operator Nonfinite(i)
        @operator Overflow(i)
        @relations begin
            P(i)*ZeroScale(i) => 0*(1/i)
            P(i)*Quotient(i) => 1/i
            @when (i != 0) P(i)*GuardedZero(i) => 0*(1/i)
            @when (i != 0) P(i)*GuardedQuotient(i) => 1/i
            P(i)*RationalZero(i) => 0*(1//i)
            P(i)*NegativePower(i) => 0*(i^-1)
            P(i)*Nested(i) => 0*(1/(1/i))
            @when (0*(1/i) == 0) P(i)*GuardOperand(i) => 1
            P(i)*Nonfinite(i) => Inf
            P(i)*Overflow(i) => 1e308 * 1e308
        end
    end

    @variables i
    algebra = IndexedDivision(:indexed_division)
    unit = operator(identitymap(algebra.space))
    typed_zero = simplify(0 * unit)
    established = Relations(assumptions=(Assumption(i, Nonzero()), Assumption(1/i, Nonzero())))
    family_words(label) = map((algebra.ZeroScale, algebra.Quotient, algebra.GuardedZero,
                              algebra.GuardedQuotient, algebra.RationalZero,
                              algebra.NegativePower, algebra.Nested, algebra.GuardOperand)) do family
        algebra.P(label) * family(label)
    end

    for label in (i, 0), word in family_words(label)
        @test simplify(word) == word
    end
    expected(label) = (typed_zero, (1/label) * unit, typed_zero, (1/label) * unit,
                       typed_zero, typed_zero, typed_zero, unit)
    symbolic = family_words(i)
    @test map(word -> simplify(word, established), symbolic) == Base.setindex(expected(i), symbolic[5], 5)
    @test map(simplify, family_words(2)) == expected(2)
    for family in (algebra.Nonfinite, algebra.Overflow)
        word = algebra.P(2) * family(2)
        @test simplify(word) == word
    end
end
