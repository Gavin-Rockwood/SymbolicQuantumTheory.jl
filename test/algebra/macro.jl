@testset "@algebra charge shifts and families" begin
    function declare_transmon(o, Algebra, scale)
        @algebra transmon operators=o begin
            @generators charge shift_plus shift_minus
            @adjoints begin
                charge => charge
                shift_plus => shift_minus
            end
            @invertible shift_plus shift_minus
            @parameters begin
                factor = scale
                shift_weight = factor // 2
            end
            @commutation_rules begin
                [o.charge, o.shift_plus] => o.shift_plus
                [o.charge, o.shift_minus] => -o.shift_minus
            end
            @product_rules begin
                o.shift_plus * o.shift_minus => 1
                o.shift_minus * o.shift_plus => 1
            end
            @derived begin
                jump = shift_weight * (o.shift_plus + o.shift_minus)
            end
            @eigenfamily charge(n::Int) begin
                orthogonal = true
                o.charge * charge(n) => n * charge(n)
                o.shift_plus * charge(n) => charge(n + 1)
                o.shift_minus * charge(n) => charge(n - 1)
                o.jump * charge(n) => shift_weight * (charge(n + 1) + charge(n - 1))
            end
            @notation begin
                charge => (label=latex ? "\\hat{N}" : "N", scripted=false)
            end
        end
        @test o === :original
        @test !(@isdefined charge)
        @test !(@isdefined jump)
        @test !(@isdefined factor)
        transmon
    end

    transmon = declare_transmon(:original, nothing, 1)
    @test generators(transmon) == (:charge, :shift_plus, :shift_minus)
    @test adjoints(transmon) == (charge=:charge, shift_plus=:shift_minus, shift_minus=:shift_plus)
    @test parameters(transmon) == (factor=1, shift_weight=1//2)
    @test family_names(transmon) == (:charge,)
    @test !isempty(product_rules(transmon))
    @test !isempty(commutation_rules(transmon))

    h = HilbertSpace(:transmon; algebra=transmon)
    o = operators(h)
    @test o.shift_minus' == o.shift_plus
    @test simplify(o.shift_plus * o.shift_minus) == identityoperator(h)
    @test simplify(commutator(o.charge, o.shift_plus) - o.shift_plus) == zerooperator(h)
    @test SymbolicQuantumTheory.math_generator(o.charge, false) == "N"
    @test SymbolicQuantumTheory.math_generator(o.charge, true) == "\\hat{N}"
    @test derived_operators(transmon) == (:jump,)
    @test derived_operators(h).jump == o.jump == (o.shift_plus + o.shift_minus) / 2
    charge = eigenfamilies(h).charge
    @test simplify(o.charge * charge(2)) == 2charge(2)
    @test simplify(o.jump * charge(2)) == (charge(3) + charge(1)) / 2

    @eigenfamily external(n::Int) operators=o begin
        o.offset * external(n) => n * external(n)
    end
    @commutation_rules offset_rules operators=o begin
        [o.offset, o.shift_plus] => 0
    end
    @algebra child parent=transmon operators=o begin
        @generators offset
        @adjoints begin
            offset => offset
        end
        @parameters begin
            shift_weight = 2
        end
        families = (external=external,)
        commutation_rules = offset_rules
        @derived begin
            shifted = o.jump + shift_weight * o.offset
        end
    end
    child_space = HilbertSpace(:extended_transmon; algebra=child)
    p = operators(child_space)
    @test keys(p) == (:charge, :shift_plus, :shift_minus, :offset, :jump, :shifted)
    @test p.shifted == p.jump + 2p.offset
    @test p.jump == (p.shift_plus + p.shift_minus) / 2
    @test parameters(child) == (factor=1, shift_weight=2)
    @test family_names(child) == (:charge, :external)
    @test eigenfamily(child_space, :charge)(2) != charge(2)
    @test simplify(p.offset * ket(child_space, :external, 2)) == 2ket(child_space, :external, 2)
    @test simplify(commutator(p.charge, p.shift_plus) - p.shift_plus) == zerooperator(child_space)
    @test simplify(commutator(p.offset, p.shift_plus)) == zerooperator(child_space)
end

@testset "@algebra oscillator and basis conversions" begin
    @algebra oscillator operators=b begin
        @generators a adag n x
        @adjoints begin
            a => adag
            n => n
            x => x
        end
        @commutation_rules begin
            [b.a, b.adag] => 1
            [b.n, b.a] => -b.a
            [b.n, b.adag] => b.adag
        end
        ladder_basis = (:a, :adag, :n)
        @representation ladder begin
            b.x => b.a + b.adag
        end
        @representation number_product begin
            b.n => b.adag * b.a
        end
    end
    h = HilbertSpace(:oscillator; algebra=oscillator)
    o = operators(h)
    @test to_ladder(o.x) == o.a + o.adag
    @test rewrite(o.n; basis=:number_product) == o.adag * o.a
    @test simplify(commutator(o.a, o.adag) - identityoperator(h)) == zerooperator(h)
    off = BlockDecomposition(h, _ -> zerooperator(h))
    sol = solve_generator(EigenoperatorSolver(), 2o.n, o.a + o.adag, off)
    @test SymbolicQuantumTheory.sw_zero(sol.generator - (o.adag - o.a)/2, (h,))
end

@testset "@algebra Pauli and fermion rules" begin
    @algebra spin operators=o begin
        @generators x y z
        @adjoints begin
            x => x
            y => y
            z => z
        end
        @product_rules begin
            o.x * o.x => 1
            o.y * o.y => 1
            o.z * o.z => 1
            o.x * o.y => im * o.z
            o.y * o.x => -im * o.z
            o.y * o.z => im * o.x
            o.z * o.y => -im * o.x
            o.z * o.x => im * o.y
            o.x * o.z => -im * o.y
        end
        spin_basis = (:x, :y, :z)
    end
    h = HilbertSpace(:spin; algebra=spin)
    s = operators(h)
    @test simplify(s.x^2) == identityoperator(h)
    @test simplify(commutator(s.x, s.y) - 2im*s.z) == zerooperator(h)

    @algebra fermion operators=o begin
        @generators c cd
        @adjoints begin
            c => cd
        end
        @anticommutation_rules begin
            [o.c, o.cd] => 1
        end
        @product_rules begin
            o.c * o.c => 0
            o.cd * o.cd => 0
        end
    end
    k = HilbertSpace(:fermion; algebra=fermion)
    c = operators(k).c
    @test !isempty(anticommutation_rules(fermion))
    @test simplify(c^2) == zerooperator(k)
    @test simplify(anticommutator(c, c') - identityoperator(k)) == zerooperator(k)
end

@testset "@algebra declaration errors" begin
    @algebra same_name operators=same_name begin
        @generators x
        @derived begin
            twice = 2same_name.x
        end
    end
    same_space = HilbertSpace(:same_name; algebra=same_name)
    @test operators(same_space).twice == 2operators(same_space).x
    @test_throws "expected an operator namespace binding" macroexpand(@__MODULE__,
        :(@algebra bad namespace=o begin end))
    @test_throws "unknown algebra section" macroexpand(@__MODULE__,
        :(@algebra bad operators=o begin @custom begin end end))
    @test_throws "duplicate name" macroexpand(@__MODULE__,
        :(@algebra bad operators=o begin @generators a a end))
    @test_throws "conflicting adjoint partners" macroexpand(@__MODULE__,
        :(@algebra bad operators=o begin
            @adjoints begin
                a => b
                b => c
            end
        end))
    @test_throws "expected o.generator" macroexpand(@__MODULE__,
        :(@algebra bad operators=o begin
            @representation ladder begin
                o.a + o.b => o.c
            end
        end))
    @test_throws "parent must be an Algebra" (@algebra bad parent=1 operators=o begin end)
    @test_throws "unknown generator `missing` in @notation" (@algebra bad operators=o begin
        @notation begin
            missing => (label="M", scripted=false)
        end
    end)
    @test_throws "unknown generator `missing` in @representation" (@algebra bad operators=o begin
        @generators x
        @representation ladder begin
            o.missing => o.x
        end
    end)
    @test_throws "duplicate family `f`" (@algebra bad operators=o begin
        @generators x
        families = (f=identity,)
        @eigenfamily f(n) begin
            o.x * f(n) => n * f(n)
        end
    end)
end
