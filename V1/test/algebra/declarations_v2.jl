@testset "declarative generator rules" begin
    @product_rules exact_products operators=o begin
        o.up * o.down => 1
        o.down * o.up => 1
        o.nilpotent^2 => 0
    end
    @commutation_rules charge_relations operators=o begin
        [o.charge, o.up] => o.up
        [o.charge, o.down] => -o.down
        [o.charge, o.charge] => 0
    end
    @anticommutation_rules parity_relations operators=o begin
        [o.parity, o.up] => 0
        [o.parity, o.parity] => 2
    end
    alg = Algebra(; name=:charge_algebra, generators=(:charge, :up, :down, :parity, :nilpotent),
        adjoints=(up=:down, down=:up), product_rules=exact_products,
        commutation_rules=(charge_relations,), anticommutation_rules=parity_relations,
        derived=(twice_jump=o -> 2o.jump, jump=o -> (o.up + o.down)/2),
        parameters=(energy=2,))
    h = HilbertSpace(:h; algebra=alg)
    o = operators(h)
    @test exact_products isa ProductRules
    @test charge_relations isa CommutationRules
    @test parity_relations isa AnticommutationRules
    @test first(exact_products).left === (:up, :down)
    @test simplify(o.up*o.down) == identityoperator(h)
    @test simplify(o.down*o.up) == identityoperator(h)
    @test simplify(o.nilpotent^2) == zerooperator(h)
    @test simplify(o.parity^2) == identityoperator(h)
    @test simplify(o.parity*o.up) == -o.up*o.parity
    @test commutator(o.charge, o.up) == o.up
    @test commutator(o.charge, o.down) == -o.down
    @test expand(o.charge*o.up^3) == expand(o.up^3*o.charge + 3o.up^3)
    @test commutator(o.charge, o.up^3) == 3o.up^3
    @test anticommutator(o.parity, o.up) == zerooperator(h)
    @test commutator(o.charge, o.jump) == expand((o.up-o.down)/2)
    @test keys(o) === (:charge, :up, :down, :parity, :nilpotent, :twice_jump, :jump)
    @test o.twice_jump == o.up + o.down
    @test derived_operators(h) == (twice_jump=o.up + o.down, jump=(o.up + o.down)/2)
    @test derived_operators(alg) === (:twice_jump, :jump)
    @test generators(alg) === (:charge, :up, :down, :parity, :nilpotent)
    @test adjoints(alg) === (up=:down, down=:up)
    @test parameters(alg) === (energy=2,)
    @test family_names(alg) === ()
    @test product_rules(alg) === (exact_products,)
    @test commutation_rules(alg) === (charge_relations,)
    @test anticommutation_rules(alg) === (parity_relations,)
    @test occursin(":charge_algebra", repr(alg))
    @test occursin("up' = down", repr(MIME"text/plain"(), alg))
    @test occursin("[charge, up] => o.up", repr(MIME"text/plain"(), alg))

    @product_rules child_exact operators=o begin
        o.charge * o.up => o.down
    end
    @commutation_rules child_brackets operators=o begin
        [o.charge, o.up] => 6
        [o.down, o.parity] => o.down
    end
    callback(a,b) = a.atom.name === :down && b.atom.name === :up ? 2 : nothing
    child = Algebra(alg; generators=(:fresh,), product_rules=child_exact,
        commutation_rules=child_brackets, product_rule=callback,
        derived=(shifted=o -> o.jump + o.fresh,))
    g = HilbertSpace(:g; algebra=child)
    p = operators(g)
    @test simplify(p.charge*p.up) == p.down
    @test commutator(p.down, p.parity) == p.down
    @test simplify(p.down*p.up) == 2identityoperator(g)
    @test simplify(p.up*p.down) == identityoperator(g)
    @test commutator(p.charge, p.down) == -p.down
    @test p.shifted == p.jump + p.fresh
    @test product_rules(child) === (child_exact, exact_products)
    @test commutation_rules(child) === (child_brackets, charge_relations)
    @test simplify((p.up*p.down) * (o.up*o.down)) == simplify(identityoperator(g)*identityoperator(h))
end

@testset "symbolic scalar generator relations" begin
    @variables scale
    @commutation_rules canonical_form operators=o begin
        [o.q, o.p] => im * scale
    end
    @anticommutation_rules metric operators=o begin
        [o.gamma, o.gamma] => 2scale
    end
    alg = Algebra(generators=(:q, :p, :gamma), commutation_rules=canonical_form,
        anticommutation_rules=metric)
    h = HilbertSpace(:symbolic; algebra=alg)
    o = operators(h)
    @test commutator(o.q, o.p) == (im * scale) * identityoperator(h)
    @test simplify(o.gamma^2) == scale * identityoperator(h)
end

@testset "generator rule declaration errors" begin
    @product_rules missing_operand operators=o begin
        o.a * o.missing => 1
    end
    @test_throws "undeclared generator missing" Algebra(generators=(:a,), product_rules=missing_operand)
    @product_rules missing_replacement operators=o begin
        o.a^2 => o.missing
    end
    @test_throws "undeclared operator missing" Algebra(generators=(:a,), product_rules=missing_replacement)
    @commutation_rules forward operators=o begin
        [o.a, o.b] => o.a
    end
    @commutation_rules reverse_order operators=o begin
        [o.b, o.a] => -o.a
    end
    @anticommutation_rules inconsistent operators=o begin
        [o.a, o.b] => 0
    end
    @test_throws "duplicate rule" Algebra(generators=(:a,:b), commutation_rules=(forward,forward))
    @test_throws "reverse order" Algebra(generators=(:a,:b), commutation_rules=(forward,reverse_order))
    @test_throws "duplicate rule" Algebra(generators=(:a,:b),
        commutation_rules=forward, anticommutation_rules=inconsistent)
    parent = Algebra(generators=(:a,:b), commutation_rules=forward)
    @test_throws "reverse order" Algebra(parent; commutation_rules=reverse_order)
    @test_throws "commutes with itself" macroexpand(@__MODULE__, :(
        @commutation_rules invalid operators=o begin
            [o.a, o.a] => 1
        end))

    other = HilbertSpace(:other)
    bad_result = "not a scalar"
    @product_rules bad_rules operators=o begin
        o.a^2 => bad_result
        o.b^2 => identityoperator(other)
    end
    h = HilbertSpace(:bad_rules; algebra=Algebra(generators=(:a,:b), product_rules=bad_rules))
    o = operators(h)
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.a^2)
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError simplify(o.b^2)

    invalid = Algebra(generators=(:a,), derived=(left=o -> o.right, right=o -> o.left,
        foreign=o -> identityoperator(other)))
    cyc = operators(HilbertSpace(:cyc; algebra=invalid))
    @test isoperator(cyc.a)
    @test_throws "left -> right -> left" cyc.left
    @test_throws "endomorphism on its space" cyc.foreign
    @test_throws "cannot shadow generators" Algebra(generators=(:a,), derived=(a=identity,))

    @product_rules recursive operators=o begin
        o.a^2 => o.cycle
    end
    recursive_alg = Algebra(generators=(:a,), product_rules=recursive,
        derived=(cycle=o -> simplify(o.a^2), good=o -> o.a))
    namespace = operators(HilbertSpace(:recursive; algebra=recursive_alg))
    @test_throws SymbolicQuantumTheory.SymbolicUtils.RuleRewriteError namespace.cycle
    @test namespace.good == namespace.a
end
